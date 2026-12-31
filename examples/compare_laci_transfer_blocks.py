"""Extend paired LacI transfer to reserved dates and resample both experiment axes."""

import argparse
import csv
import json
from collections import defaultdict
from math import ceil
from pathlib import Path
from random import Random
from statistics import fmean

from _conformer_sources import verify_digest
from compare_laci_paired_transfer import (
    ARCHIVE,
    DIGEST,
    DOI,
    MARGIN,
    STATES,
    UNIT,
    sign,
)

import allomt
from allomt._references import BOOTSTRAP

TARGETS = ("Q21A", "Q21M", "Y20I")
CUTOFF = "20180201"
DRAWS = 4096
SEED = 9314


def date_pairs(path):
    verify_digest(path, DIGEST)
    cells = defaultdict(list)
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            dose = float(row["IPTGuM"])
            mutant = "WT" if row["mutant"] == "wt" else row["mutant"]
            if (
                row["operator"] == "O2"
                and float(row["repressors"]) == 260
                and mutant in ("WT", *TARGETS)
                and dose in STATES
            ):
                cells[mutant, row["date"], dose].append(float(row["fold_change"]))
    paired = {}
    for mutant in ("WT", *TARGETS):
        dates = sorted({date for name, date, _ in cells if name == mutant})
        paired[mutant] = {
            date: tuple(fmean(cells[mutant, date, dose]) for dose in STATES)
            for date in dates
            if all((mutant, date, dose) in cells for dose in STATES)
        }
    return paired


def evaluate(path):
    pairs = date_pairs(path)
    training = {date: pair for date, pair in pairs["WT"].items() if date < CUTOFF}
    if len(training) != 4:
        raise ValueError("expected the four predeclared WT experiment dates")
    effects = tuple(after - before for before, after in training.values())
    effect = fmean(effects)
    results = {}
    for mutant in TARGETS:
        assay = allomt.FunctionalAssay(
            "E. coli LacI",
            "normalized transcriptional fold change",
            "1000 micromolar IPTG",
            f"WT versus {mutant}",
            "operator O2; 260 repressors per cell; Chure et al. flow cytometry",
            UNIT,
        )

        def response(before, after, name):
            def read(value):
                return (
                    None
                    if value is None
                    else allomt.FunctionalReadout(value, UNIT, DOI)
                )

            return allomt.ProbeResponse(
                assay,
                name,
                "Chure et al. paired normalization",
                "additive",
                read(before),
                read(after),
            )

        source = response(
            *(fmean(pair[i] for pair in training.values()) for i in (0, 1)), "WT"
        )
        dates = {date: pair for date, pair in pairs[mutant].items() if date >= CUTOFF}
        if len(dates) < 4 or training.keys() & dates.keys():
            raise ValueError("reserved experiment dates are insufficient or overlap")
        rows = []
        for date, (before, measured) in dates.items():
            forecast = allomt.compare_response_scales(
                source,
                response(before, None, mutant),
                tolerance=allomt.ThermodynamicQuantity(MARGIN, UNIT),
            )
            baseline, transfer = (
                forecast.results[rule].prediction.value
                for rule in ("baseline", "additive")
            )
            rows.append(
                {
                    "date": date,
                    "before": before,
                    "measured": measured,
                    "baseline": baseline,
                    "transfer": transfer,
                    "gain": abs(baseline - measured) - abs(transfer - measured),
                    "observed_direction": sign(measured - before),
                    "predicted_direction": sign(transfer - before),
                }
            )
        rng = Random(SEED)
        resampled = []
        for _ in range(DRAWS):
            sampled_effect = fmean(rng.choices(effects, k=len(effects)))
            sampled_dates = rng.choices(tuple(dates.values()), k=len(dates))
            resampled.append(
                fmean(
                    abs(before - after) - abs(before + sampled_effect - after)
                    for before, after in sampled_dates
                )
            )
        resampled.sort()
        interval = tuple(resampled[ceil(p * DRAWS) - 1] for p in (0.025, 0.975))
        results[mutant] = {
            "reserved_dates": rows,
            "mean_gain": fmean(r["gain"] for r in rows),
            "empirical_central_95_percent": interval,
            "useful_gain_supported_by_resampling": interval[0] >= MARGIN,
        }

        def readout(value):
            return allomt.FunctionalReadout(value, UNIT, DOI)

        conditional = allomt.assess_functional_prediction_gain(
            tuple(
                allomt.FunctionalPredictionBlock(
                    row["date"],
                    readout(row["measured"]),
                    readout(row["baseline"]),
                    readout(row["transfer"]),
                )
                for row in rows
            ),
            endpoint=f"{mutant} fold change at 1000 micromolar IPTG",
            independence="paired experiment dates within this variant; conditional on the four-date WT fit; variants are not independent",
            minimum_gain=MARGIN,
            max_draws=DRAWS,
            seed=SEED,
        )
        results[mutant]["conditional_test_block_gain"] = {
            "mean": conditional.mean_gain,
            "percentile_interval": conditional.percentile_interval,
            "useful_gain": conditional.useful_gain,
            "resampling": conditional.resampling,
            "draws": conditional.draws,
            "limitation": "fixed WT training fit; compare with the separate two-axis uncertainty above",
        }
    return {
        "training_dates": training,
        "source_effect": effect,
        "targets": results,
        "resampling": {
            "draws": DRAWS,
            "seed": SEED,
            "unit": "paired experiment date, separately on source and target axes",
        },
        "limitations": "same publication and assay; shared WT calibration; no cross-laboratory or cross-family independence; uncertainty conditional on observed dates",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("--bibtex", type=Path, required=True)
    args = parser.parse_args()
    import ackredit

    with ackredit.session("LacI reserved experiment blocks"), allomt.attribution():
        result = evaluate(args.data)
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
        ackredit.register_item(**BOOTSTRAP)
        ackredit.track_item(
            BOOTSTRAP["id"],
            roles=["scientific_criterion"],
            context={
                "unit": "experiment date; source and target resampled independently"
            },
        )
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
