"""Classify GRB2 sign reversals in the R18 abundance-preserved cycle panel."""

import argparse
import json
from collections import Counter
from dataclasses import asdict
from math import hypot
from pathlib import Path

from compare_grb2_epistasis import read_observations, variant
from compare_grb2_interventions import DIGESTS, cite

import allomt as allo


def controlled_cycles(records):
    binding, abundance = records["binding"], records["abundance"]
    wt, wt_se = abundance[()]
    for key in sorted(k for k in binding if len(k) == 2):
        singles = (key[:1], key[1:])
        if any(k not in binding for k in singles):
            continue
        if not all(
            k in abundance
            and abundance[k][0] - wt - 1.96 * hypot(abundance[k][1], wt_se) >= -0.25
            for k in (*singles, key)
        ):
            continue
        yield key, tuple(variant("binding", k, binding[k]) for k in ((), *singles, key))


def evaluate(records):
    rows, example = [], None
    for key, variants in controlled_cycles(records):
        cycle = allo.assess_mutation_epistasis(
            *variants, response="probe_only", neutral_margin=0.1
        )
        strict = allo.classify_mutation_sign_epistasis(cycle, neutral_margin=0)
        practical = allo.classify_mutation_sign_epistasis(cycle, neutral_margin=0.1)
        rows.append(
            {
                "substitutions": key,
                "strict_point": strict.point_class,
                "strict_bounded": strict.bounded_class,
                "margin01_point": practical.point_class,
                "margin01_bounded": practical.bounded_class,
                "effects": [asdict(e) for e in strict.effects],
            }
        )
        if example is None:
            example = variants
    return rows, example


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path, required=True)
    args = parser.parse_args()
    import ackredit

    records, duplicates = read_observations(args.inputs)
    rows, example = evaluate(records)
    if example is None:
        raise ValueError("no complete abundance-preserved cycles")
    with ackredit.session("GRB2 sign-epistasis receiving"), allo.attribution():
        cite(ackredit, "observations")
        cycle = allo.assess_mutation_epistasis(
            *example, response="probe_only", neutral_margin=0.1
        )
        credited = allo.classify_mutation_sign_epistasis(cycle, neutral_margin=0)
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    result = {
        "kind": "retrospective observed-response cycles, not latent allostery or organismal fitness",
        "source_sha256": DIGESTS["model_data.txt"],
        "duplicates": duplicates,
        "selection": "R18 complete binding cycles with all single/double abundance lower differences >= -0.25, using 1.96 reported SE and shared WT; no sign-outcome selection",
        "cycles": len(rows),
        "summary": {
            key: dict(Counter(r[key] for r in rows))
            for key in (
                "strict_point",
                "strict_bounded",
                "margin01_point",
                "margin01_bounded",
            )
        },
        "rows": rows,
        "attribution": credited.attribution,
        "limitations": "Shared WT and single mutants mean these cycles are not independent tests. Enclosing readout bounds are not simultaneous confidence bounds. Zero margin defines strict sign; 0.1 is a separate response-scale sensitivity. An abundance filter reduces one confound but does not prove allostery.",
    }
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
