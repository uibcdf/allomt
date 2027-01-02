"""Calibrate paired LacI dose measurements and replay a reserved-date experiment choice."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from dataclasses import asdict
from math import isclose, log2
from pathlib import Path
from statistics import fmean

from _conformer_sources import verify_digest
from compare_laci_categorical_forecasts import MARGIN, OUTCOMES, observed
from compare_laci_paired_transfer import ARCHIVE, DIGEST, DOI
from compare_laci_transfer_blocks import CUTOFF

import allomt as allo

CONSTRUCTS = ("WT", "Q21A", "Y20I")
DOSES = (5, 25, 1000)
DESIGNS = tuple(
    allo.CategoricalMeasurementDesign(
        f"dose_{dose:04}",
        f"Fold-change category at {dose} micromolar IPTG relative to zero",
        OUTCOMES,
        1,
    )
    for dose in DOSES
)


def receive_panel(path, *, constructs=CONSTRUCTS):
    verify_digest(path, DIGEST)
    cells = defaultdict(list)
    dates = set()
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            mutant = "WT" if row["mutant"] == "wt" else row["mutant"]
            if (
                mutant not in constructs
                or row["operator"] != "O2"
                or float(row["repressors"]) != 260
            ):
                continue
            date = row["date"]
            dose = float(row["IPTGuM"])
            dates.add((mutant, date))
            if dose in (0, *DOSES):
                cells[mutant, date, dose].append(float(row["fold_change"]))
    blocks, missing, inputs = [], [], []
    for mutant, date in sorted(dates):
        absent = tuple(
            dose for dose in (0, *DOSES) if (mutant, date, dose) not in cells
        )
        if absent:
            missing.append({"construct": mutant, "date": date, "missing_doses": absent})
            continue
        readings = tuple(fmean(cells[mutant, date, dose]) for dose in (0, *DOSES))
        labels = tuple(
            observed(date, (readings[0], reading), mutant).outcome
            for reading in readings[1:]
        )
        blocks.append(
            allo.JointCalibrationBlock(
                date,
                mutant,
                labels,
                f"{DOI}; O2 and 260 repressors, means within the physical date",
            )
        )
        inputs.append(
            {
                "construct": mutant,
                "date": date,
                "dose_means": readings,
                "labels": labels,
            }
        )
    return blocks, missing, inputs


def split_dates(blocks, *, cutoff=CUTOFF):
    calibration = tuple(b for b in blocks if b.block_id < cutoff)
    verification = tuple(b for b in blocks if b.block_id >= cutoff)
    if {b.block_id for b in calibration} & {b.block_id for b in verification}:
        raise ValueError(
            "calibration and evaluation cannot share dates across constructs"
        )
    return calibration, verification


def score_pairs(fitted, reserved):
    index = {d.measurement_id: i for i, d in enumerate(fitted.designs)}
    results = []
    for pair in fitted.pairs:
        first, second = (index[pair.likelihood.first], index[pair.likelihood.second])
        codes = {p: str(i) for i, p in enumerate(pair.outcome_pairs)}
        for label, forecast, baseline in zip(
            fitted.hypotheses, pair.forecasts, pair.independent_baselines, strict=True
        ):
            rows = tuple(
                allo.CategoricalObservation(
                    b.block_id,
                    codes[b.outcomes[first], b.outcomes[second]],
                    b.provenance,
                )
                for b in reserved
                if b.hypothesis_id == label
            )
            assessment = allo.assess_categorical_forecasts(
                forecast,
                observations=rows,
                baseline=baseline.probabilities,
                baseline_context="product of the fitted pair's own marginals",
                transfer_assumptions="same construct and assay, distinct held-out measurement dates",
            )
            results.append(
                {
                    "construct": label,
                    "pair": (DOSES[first], DOSES[second]),
                    "outcome_order": pair.outcome_pairs,
                    "observed_date_count": len(rows),
                    "joint_brier": assessment.mean_forecast_brier,
                    "product_brier": assessment.mean_baseline_brier,
                    "joint_log_bits": assessment.mean_forecast_log_bits,
                    "product_log_bits": assessment.mean_baseline_log_bits,
                    "coverage": [
                        asdict(x)
                        for x in allo.summarize_categorical_outcome_coverage(assessment)
                    ],
                    "credit": assessment.attribution,
                }
            )
    return results


def _observed_plan(plan, reserved):
    positions = {design.measurement_id: i for i, design in enumerate(DESIGNS)}
    responses = []
    for b in reserved:
        if plan.selected_first is None:
            ids = ()
            first_posterior = plan.plan.prior
            post = plan.plan.prior
        else:

            def observation(measurement_id, block=b):
                return allo.MechanismObservation(
                    plan.plan.question,
                    measurement_id,
                    block.outcomes[positions[measurement_id]],
                    block.provenance,
                )

            first = observation(plan.selected_first)
            state = allo.update_two_step_mechanism_hypotheses(plan, first)
            first_posterior = tuple(h.prior_probability for h in state.hypotheses)
            ids = (plan.selected_first,)
            if state.next_measurement is not None:
                ids = (*ids, state.next_measurement.measurement_id)
                state = allo.update_two_step_mechanism_hypotheses(
                    plan, first, observation(ids[-1])
                )
            post = tuple(h.prior_probability for h in state.hypotheses)
        max_value = max(post)
        labels = tuple(h.hypothesis_id for h in plan.plan.hypotheses)
        winners = [
            label
            for label, p in zip(labels, post, strict=True)
            if isclose(p, max_value, rel_tol=0, abs_tol=1e-12)
        ]
        true_label = labels.index(b.hypothesis_id)
        actual = post[true_label]
        initial = first_posterior[true_label]
        responses.append(
            {
                "construct": b.hypothesis_id,
                "date": b.block_id,
                "measurements": ids,
                "posterior": dict(zip(labels, post, strict=True)),
                "prediction": winners[0] if len(winners) == 1 else None,
                "first_label_log_bits": -log2(initial) if initial else None,
                "true_label_log_bits": -log2(actual) if actual else None,
            }
        )
    return responses


def run(path):
    blocks, missing, inputs = receive_panel(path)
    calibration, reserved = split_dates(blocks)
    fit = allo.calibrate_joint_measurements(
        designs=DESIGNS,
        hypotheses=CONSTRUCTS,
        blocks=calibration,
        cost_unit="readout slots",
        total_pseudocount=9,
        assumptions="same-date aliquots on the complete dose axis with known construct labels",
    )
    question = allo.AllostericMechanismQuestion(
        "LacI",
        "WT, Q21A or Y20I",
        "IPTG dose",
        "transcriptional fold-change category",
        "operator O2 and 260 repressors",
    )
    base = allo.plan_mechanism_measurement(
        question,
        hypotheses=tuple(
            allo.AllostericHypothesis(
                c,
                f"reporter signature of {c}",
                1 / 3,
                "equal declared construct priors",
            )
            for c in CONSTRUCTS
        ),
        measurements=fit.measurements,
        budget=2,
        cost_unit="readout slots",
    )
    alternatives = {
        "joint": tuple(p.likelihood for p in fit.pairs),
        "independent": tuple(
            allo.JointMeasurementLikelihood(
                p.likelihood.first,
                p.likelihood.second,
                p.independent_baselines,
                "product of paired calibration marginals",
            )
            for p in fit.pairs
        ),
    }
    results = {}
    for name, likelihoods in alternatives.items():
        plan = allo.plan_two_step_mechanism_measurements(
            base,
            joint_likelihoods=likelihoods,
            assumptions=f"{name} paired-date dose response model",
        )
        results[name] = {
            "selected_first": plan.selected_first,
            "decisions": [asdict(c) for c in plan.candidates],
            "observations": _observed_plan(plan, reserved),
            "credit": plan.attribution,
        }
    return {
        "source_sha256": DIGEST,
        "dose_order": (0, *DOSES),
        "margin": MARGIN,
        "date_split": CUTOFF,
        "training_summary": dict(Counter(b.hypothesis_id for b in calibration)),
        "reserved_summary": dict(Counter(b.hypothesis_id for b in reserved)),
        "missing_dates": missing,
        "date_observations": inputs,
        "calibration": asdict(fit),
        "pair_scores": score_pairs(fit, reserved),
        "adaptive": results,
        "claim": "Classification of observed construct labels within one published assay. Dates can be shared across constructs and dose readouts.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--bibtex", required=True, type=Path)
    args = parser.parse_args()
    import ackredit

    with ackredit.session("LacI paired-dose calibration"), allo.attribution():
        ackredit.register_item(
            id=f"doi:{ARCHIVE}",
            doi=ARCHIVE,
            type="dataset",
            year=2019,
            title="Data and analysis for the energetics of molecular adaptation in transcriptional regulation",
            authors=["Chure, Griffin", "Razo-Mejia, Manuel", "Phillips, Rob"],
        )
        ackredit.track_item(
            f"doi:{ARCHIVE}",
            roles=["data_source"],
            context={"article": DOI, "sha256": DIGEST},
        )
        result = run(args.table)
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
