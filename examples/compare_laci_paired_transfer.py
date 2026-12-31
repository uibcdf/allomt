"""Forecast LacI induction in a reserved preparation using paired experiment dates."""

import argparse
import csv
import json
from collections import defaultdict
from itertools import product
from math import ceil
from pathlib import Path
from statistics import fmean

from _conformer_sources import verify_digest

import allomt
from allomt._references import BOOTSTRAP

DIGEST = "69bb8960329ae7a40e36f61f7df931a68c417214a9519b18ba10682ae5d96aa9"
DOI = "10.1073/pnas.1907869116"
ARCHIVE = "10.5281/zenodo.2721798"
SOURCE = "F164T"
TARGET = "Q294V"
STATES = (0.0, 1000.0)
MARGIN = 0.10
UNIT = "dimensionless"
ASSAY = allomt.FunctionalAssay(
    "E. coli LacI",
    "normalized transcriptional fold change",
    "1000 µM IPTG",
    f"{SOURCE} versus {TARGET}",
    "operator O2; 260 repressors per cell; Chure et al. flow cytometry",
    UNIT,
)


def date_pairs(path):
    verify_digest(path, DIGEST)
    cells = defaultdict(list)
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["operator"] != "O2" or float(row["repressors"]) != 260:
                continue
            dose, mutant = float(row["IPTGuM"]), row["mutant"]
            if mutant in (SOURCE, TARGET) and dose in STATES:
                cells[row["date"], mutant, dose].append(float(row["fold_change"]))
    keys = tuple(product((SOURCE, TARGET), STATES))
    for date in sorted({key[0] for key in cells}):
        if all((date, *key) in cells for key in keys):
            yield date, {key: fmean(cells[date, *key]) for key in keys}


def compare(before, after, preparation, provenance):
    def readout(value):
        return (
            None if value is None else allomt.FunctionalReadout(value, UNIT, provenance)
        )

    return allomt.ProbeResponse(
        ASSAY,
        preparation,
        "Chure et al. paired normalization",
        "additive",
        readout(before),
        readout(after),
    )


def sign(value):
    return (
        "increased"
        if value > MARGIN
        else "decreased"
        if value < -MARGIN
        else "within_margin"
    )


def evaluate(path):
    dates = dict(date_pairs(path))
    train = [day for day in dates if day.startswith("2018")]
    reserved = [day for day in dates if day.startswith("2019")]
    if set(train + reserved) != set(dates) or min(len(train), len(reserved)) < 3:
        raise ValueError("expected complete paired dates in two predeclared years")
    source = compare(
        *(fmean(dates[day][SOURCE, dose] for day in train) for dose in STATES),
        SOURCE,
        f"{DOI}, training dates {', '.join(train)}",
    )
    rows = []
    for day in reserved:
        untreated, measured = (dates[day][TARGET, dose] for dose in STATES)
        target = compare(untreated, None, TARGET, f"{DOI}, {day}")
        forecast = allomt.compare_response_scales(
            source,
            target,
            tolerance=allomt.ThermodynamicQuantity(MARGIN, UNIT),
        )
        baseline, transfer = (
            forecast.results[rule].prediction.value for rule in ("baseline", "additive")
        )
        rows.append(
            {
                "date": day,
                "measured": measured,
                "baseline": baseline,
                "transfer": transfer,
                "observed_direction": sign(measured - untreated),
                "predicted_direction": sign(transfer - untreated),
                "gain": abs(baseline - measured) - abs(transfer - measured),
            }
        )
    gains = tuple(row["gain"] for row in rows)
    if len(gains) ** len(gains) > 100_000:
        raise ValueError("exact resampling exceeds the declared example budget")
    resampled = sorted(fmean(draw) for draw in product(gains, repeat=len(gains)))
    bounds = tuple(resampled[ceil(p * len(resampled)) - 1] for p in (0.025, 0.975))
    return {
        "training_dates": train,
        "training_source_effect": source.with_probe.value - source.without_probe.value,
        "reserved_dates": rows,
        "mean_gain": fmean(gains),
        "resampling_draws": len(resampled),
        "empirical_central_95_percent": bounds,
        "useful_gain_supported_by_resampling": bounds[0] >= MARGIN,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("--bibtex", type=Path)
    args = parser.parse_args()
    result = evaluate(args.data)
    if args.bibtex:
        import ackredit

        with ackredit.session("LacI paired functional transfer"):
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
                context={"article": DOI, "file": "compiled_data.csv", "sha256": DIGEST},
            )
            ackredit.register_item(**BOOTSTRAP)
            ackredit.track_item(BOOTSTRAP["id"], roles=["scientific_criterion"])
            args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
