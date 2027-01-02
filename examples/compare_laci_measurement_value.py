"""Test whether paying for a second LacI readout improves held-out prediction."""

import argparse
import json
from collections import Counter, defaultdict
from dataclasses import asdict
from math import log2
from pathlib import Path
from statistics import fmean

from compare_laci_categorical_forecasts import MARGIN
from compare_laci_paired_measurements import (
    CONSTRUCTS,
    DESIGNS,
    DOSES,
    _observed_plan,
    receive_panel,
    split_dates,
)
from compare_laci_paired_transfer import ARCHIVE, DIGEST, DOI
from compare_laci_transfer_blocks import CUTOFF

import allomt as allo
from allomt._references import LOGARITHMIC_SCORE

SECOND_PANEL = ("F164T", "Q294V")
SECOND_CUTOFF = "20190101"
DEPENDENCE_WEIGHTS = (0.0, 0.5, 1.0)
SECOND_THRESHOLDS = (0.0, 0.05)


def _paired_dates(rows, *, baseline_field):
    by_date = defaultdict(list)
    for row in rows:
        if row[baseline_field] is None or row["true_label_log_bits"] is None:
            raise ValueError("an unsupported observed construct has infinite log loss")
        by_date[row["date"]].append(row)
    return tuple(
        allo.PairedLossBlock(
            date,
            fmean(r[baseline_field] for r in grouped),
            fmean(r["true_label_log_bits"] for r in grouped),
            "averaged construct losses within date: "
            + ", ".join(row["construct"] for row in grouped),
        )
        for date, grouped in sorted(by_date.items())
    )


def _best_single_losses(plan, reserved, constructs):
    selected = plan.selected_measurement_id
    if selected is None:
        return {(b.hypothesis_id, b.block_id): log2(len(constructs)) for b in reserved}
    index = next(i for i, d in enumerate(DESIGNS) if d.measurement_id == selected)
    rows = {}
    for b in reserved:
        observed = allo.MechanismObservation(
            plan.question, selected, b.outcomes[index], b.provenance
        )
        updated = allo.update_mechanism_hypotheses(plan, observed)
        probability = next(
            h.prior_probability
            for h in updated.hypotheses
            if h.hypothesis_id == b.hypothesis_id
        )
        rows[b.hypothesis_id, b.block_id] = -log2(probability) if probability else None
    return rows


def evaluate(path, constructs, cutoff):
    blocks, missing, inputs = receive_panel(path, constructs=constructs)
    calibration, reserved = split_dates(blocks, cutoff=cutoff)
    if {b.hypothesis_id for b in reserved} != set(constructs):
        raise ValueError("reserved panel must cover every declared construct")
    fit = allo.calibrate_joint_measurements(
        designs=DESIGNS,
        hypotheses=constructs,
        blocks=calibration,
        cost_unit="readout slots",
        total_pseudocount=9,
        assumptions="complete dose records on the same physical date and known construct",
    )
    question = allo.AllostericMechanismQuestion(
        "LacI",
        "; ".join(constructs),
        "IPTG dose",
        "transcriptional fold-change category",
        "operator O2 and 260 repressors",
    )
    one_step = allo.plan_mechanism_measurement(
        question,
        hypotheses=tuple(
            allo.AllostericHypothesis(
                c,
                f"reporter signature of {c}",
                1 / len(constructs),
                "equal declared construct priors",
            )
            for c in constructs
        ),
        measurements=fit.measurements,
        budget=2,
        cost_unit="readout slots",
    )
    best_single_losses = _best_single_losses(one_step, reserved, constructs)
    scenarios = []
    for weight in DEPENDENCE_WEIGHTS:
        tables = allo.blend_joint_measurement_likelihoods(fit, dependence_weight=weight)
        for threshold in SECOND_THRESHOLDS:
            plan = allo.plan_two_step_mechanism_measurements(
                one_step,
                joint_likelihoods=tables,
                assumptions="prespecified dependence sensitivity",
                minimum_second_information_bits=threshold,
            )
            rows = _observed_plan(plan, reserved)
            for row in rows:
                row["best_single_label_log_bits"] = best_single_losses[
                    row["construct"], row["date"]
                ]
            comparisons = {
                baseline: asdict(
                    allo.assess_paired_block_loss_gain(
                        _paired_dates(rows, baseline_field=field),
                        endpoint=f"held-out true construct log loss against {baseline}",
                        unit="bit",
                        independence="physical verification dates treated as exchangeable, conditional on fixed calibration",
                        seed=99,
                    )
                )
                for baseline, field in (
                    ("same_first", "first_label_log_bits"),
                    ("best_single", "best_single_label_log_bits"),
                )
            }
            scenarios.append(
                {
                    "dependence_weight": weight,
                    "minimum_second_information_bits": threshold,
                    "first_measurement": plan.selected_first,
                    "second_count": sum(len(r["measurements"]) == 2 for r in rows),
                    "correct_unique_by_construct": {
                        c: sum(r["construct"] == r["prediction"] == c for r in rows)
                        for c in constructs
                    },
                    "unresolved_ties": sum(r["prediction"] is None for r in rows),
                    "reserved_observations": rows,
                    "gain": comparisons,
                    "plan": asdict(plan),
                }
            )
    return {
        "constructs": constructs,
        "cutoff": cutoff,
        "missing_dose_records": missing,
        "calibration_counts": dict(Counter(b.hypothesis_id for b in calibration)),
        "reserved_counts": dict(Counter(b.hypothesis_id for b in reserved)),
        "calibration_dates": sorted({b.block_id for b in calibration}),
        "reserved_dates": sorted({b.block_id for b in reserved}),
        "best_single_measurement": one_step.selected_measurement_id,
        "observed_dose_means": inputs,
        "likelihood_calibration": asdict(fit),
        "scenarios": scenarios,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--bibtex", required=True, type=Path)
    args = parser.parse_args()
    import ackredit

    with (
        ackredit.session("LacI held-out second measurement sensitivity"),
        allo.attribution(),
    ):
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
        result = {
            "source_sha256": DIGEST,
            "dose_axis": (0, *DOSES),
            "margin": MARGIN,
            "r21_development_replay": evaluate(args.table, CONSTRUCTS, CUTOFF),
            "held_out_construct_panel": evaluate(
                args.table, SECOND_PANEL, SECOND_CUTOFF
            ),
            "scope": "Two within-study construct panels; no independent publication or latent mechanism labels.",
        }
        ackredit.register_item(**LOGARITHMIC_SCORE)
        ackredit.track_item(
            LOGARITHMIC_SCORE["id"],
            roles=["scientific_criterion"],
            context={
                "use": "negative log probability of the verified construct label, in bits"
            },
        )
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
