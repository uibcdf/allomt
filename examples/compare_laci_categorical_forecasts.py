"""Forecast the sign category of IPTG responses on reserved LacI dates."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from compare_laci_paired_transfer import ARCHIVE, DIGEST, DOI
from compare_laci_transfer_blocks import CUTOFF, TARGETS, date_pairs

import allomt as allo

OUTCOMES = ("decreased", "within_margin", "increased")
MARGIN = 0.02


def observed(date, pair, construct):
    before, after = pair
    effect = after - before
    label = (
        OUTCOMES[2]
        if effect > MARGIN
        else OUTCOMES[0]
        if effect < -MARGIN
        else OUTCOMES[1]
    )
    return allo.CategoricalObservation(
        date, label, f"{DOI}, {construct}: fold change {before} to {after}"
    )


def compare(path):
    pairs = date_pairs(path)
    training = tuple(
        observed(date, pair, "WT")
        for date, pair in pairs["WT"].items()
        if date < CUTOFF
    )
    if len(training) != 4:
        raise ValueError("expected four paired WT calibration dates")
    forecast = allo.calibrate_categorical_outcomes(
        endpoint="LacI induced minus basal transcriptional fold change at O2, 260 repressors",
        outcomes=OUTCOMES,
        calibration=training,
        pseudocount=1,
        exchangeability="One category per paired WT date in the calibration assay.",
    )
    targets = {}
    for target in TARGETS:
        rows = tuple(
            observed(date, pair, target)
            for date, pair in pairs[target].items()
            if date >= CUTOFF
        )
        if len(rows) < 4:
            raise ValueError("insufficient reserved-date assay blocks")
        targets[target] = {}
        empirical = tuple(count / len(training) for count in forecast.counts)
        for name, baseline in (
            ("uniform", (1 / 3,) * 3),
            ("no_change", (0, 1, 0)),
            ("empirical_frequency_diagnostic", empirical),
        ):
            assessment = allo.assess_categorical_forecasts(
                forecast,
                observations=rows,
                baseline=baseline,
                baseline_context=(
                    "post hoc comparison choice, unsmoothed probabilities derived solely from WT calibration counts"
                    if name == "empirical_frequency_diagnostic"
                    else f"frozen {name} distribution"
                ),
                transfer_assumptions=f"WT category frequencies transferred to {target} under the matched declared assay. Variants can share experiment dates.",
            )
            targets[target][name] = asdict(assessment)
    return {
        "protocol": "MolI/allomt#97 comment 23941",
        "source_sha256": DIGEST,
        "point_margin": MARGIN,
        "reserved_dates_begin": CUTOFF,
        "forecast": asdict(forecast),
        "targets": targets,
        "limits": "Retrospective transfer within one publication and assay. Scores concern an observed transcriptional category. They do not estimate mechanism-conditional likelihoods or prospective population calibration.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--bibtex", required=True, type=Path)
    args = parser.parse_args()
    import ackredit

    with ackredit.session("LacI reserved categorical responses"), allo.attribution():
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
        result = compare(args.table)
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
