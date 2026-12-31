"""Evaluate fixed DHFR residue nominations against measured DL121 growth."""

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from statistics import mean, median

from _conformer_sources import verify_digest
from screen_dhfr_communication import SOURCES, TARGET, credit_screen, run

import allomt

DATA_URL = "https://cdn.elifesciences.org/articles/68346/elife-68346-fig3-data1-v2.csv"
DATA_DIGEST = "3830ffdd22bcaff64bc52f335d5b1955ca3901232f128169ed6d366bce3f9c4f"
AA = "ACDEFGHIKLMNPQRSTVWY"
CONSTRUCT_DIFFERENCE = (37, "D", "N")  # 1RX2, DL121 source table
PAPER = "doi:10.7554/elife.68346"
DATA = "elife:68346:fig3-data1-v2"
AUTHORS = [
    "McCormick, James W.",
    "Russo, Marielle A. X.",
    "Thompson, Samuel",
    "Blevins, Aubrie",
    "Reynolds, Kimberly A.",
]


def observations(path, sequence):
    """Match all variant positions before using the recorded condition means."""
    verify_digest(path, DATA_DIGEST)
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    records = {}
    for row in rows:
        variant = row["Mut"]
        match = re.fullmatch(rf"([{AA}])(\d+)([{AA}*])", variant)
        if match is None or variant in records:
            raise ValueError(f"unexpected variant {variant!r}")
        ref, index, alt = match.groups()
        position = int(index)
        if not 1 <= position <= len(sequence):
            raise ValueError(f"variant {variant} does not match the deposited axis")
        if position == CONSTRUCT_DIFFERENCE[0]:
            if (position, sequence[position - 1], ref) != CONSTRUCT_DIFFERENCE:
                raise ValueError("unexpected reference identity at position 37")
        elif sequence[position - 1] != ref:
            raise ValueError(f"variant {variant} does not match the deposited sequence")
        lit, dark = (Decimal(row[f"{arm}_gr_avg"]) for arm in ("lit", "dk"))
        replicates = tuple(
            Decimal(row[f"{arm}_gr_{i}"]) for arm in ("lit", "dk") for i in range(1, 4)
        )
        records[variant] = (position, alt == "*" or alt == ref, lit, dark, replicates)
    if len(records) != len(sequence) * 21:
        raise ValueError("incomplete variant table")

    _, _, control_lit, control_dark, _ = records["D27N"]
    effects, coverage = defaultdict(list), Counter()
    for position, control_row, lit, dark, replicates in records.values():
        if position == CONSTRUCT_DIFFERENCE[0]:
            coverage["different_reference_residue"] += 1
        elif control_row:
            coverage["stop_or_wild_type"] += 1
        elif any(not x.is_finite() or x <= -999 for x in (lit, dark, *replicates)):
            coverage["missing_or_null"] += 1
        elif lit <= control_lit or dark <= control_dark:
            coverage["below_control"] += 1
        elif position in (*SOURCES, TARGET):
            coverage["anchor"] += 1
        else:
            effects[position].append(abs(lit - dark))
            coverage["retained"] += 1
    sites = {
        n: {"n_substitutions": len(values), "median": median(values)}
        for n, values in effects.items()
        if len(values) >= 5
    }
    return sites, dict(coverage)


def evaluate(panels, sites):
    """Compute the prespecified five-site means at matched coverage."""
    assessments = []
    for panel in panels:
        ranks = list(
            dict.fromkeys(
                n
                for path in panel["paths"]
                for n in path[1:-1]
                if n not in (*SOURCES, TARGET)
            )
        )
        sets = {
            "weighted_current": [n for n, _ in panel["current_top"]],
            "path_rank": ranks[:5],
            **{
                key: panel[key]
                for key in (
                    "unit_current_top",
                    "degree_top",
                    "closest_to_both",
                    "fewest_total_hops",
                )
            },
        }
        summaries = {}
        for method, nominees in sets.items():
            values = [sites[n]["median"] for n in nominees if n in sites]
            summaries[method] = {
                "observed": len(values),
                "nominees": nominees,
                "site_medians": [
                    float(sites[n]["median"]) if n in sites else None for n in nominees
                ],
                "mean": float(mean(values)) if len(values) == 5 else None,
            }
        current = summaries["weighted_current"]["mean"]
        baselines = [
            summary["mean"]
            for key, summary in summaries.items()
            if key != "weighted_current"
        ]
        all_resolved = current is not None and None not in baselines
        assessments.append(
            {
                "cutoff_angstrom": panel["cutoff_angstrom"],
                "source": panel["source"],
                "scores": summaries,
                "meets_gain": current >= 1.10 * max(baselines)
                if all_resolved
                else None,
            }
        )
    return assessments


def study(structure, outcomes, *, recorder=None):
    panels, results, provider, sequence = run(structure)
    sites, counts = observations(outcomes, sequence)
    assessment = evaluate(panels, sites)
    if recorder is not None:
        credit_screen(recorder, results, provider)
        recorder.register_item(
            id=DATA,
            type="dataset",
            title="DL121 relative growth rates, Figure 3 source data 1 v2",
            authors=AUTHORS,
            year=2021,
            url=DATA_URL,
        )
        recorder.track_item(
            DATA, roles=["data_source"], context={"sha256": DATA_DIGEST}
        )
        recorder.register_item(
            id=PAPER,
            type="article",
            title="Structurally distributed surface sites tune allosteric regulation",
            authors=AUTHORS,
            year=2021,
            journal="eLife",
            volume="10",
            pages="e68346",
            doi="10.7554/eLife.68346",
        )
        recorder.track_item(
            PAPER,
            roles=["scientific_criterion"],
            context={
                "criterion": "light minus dark relative growth as a proxy for allostery"
            },
        )
    return {"variants": counts, "resolved_sites": len(sites), "panels": assessment}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("structure", type=Path)
    parser.add_argument("outcomes", type=Path)
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    if args.bibtex:
        import ackredit
        import elastnetmt

        with (
            ackredit.session("DL121 evaluation"),
            allomt.attribution(),
            elastnetmt.attribution(),
        ):
            study(args.structure, args.outcomes, recorder=ackredit)
            print(ackredit.get_attribution().report("bibtex"))
        return
    print(json.dumps(study(args.structure, args.outcomes), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
