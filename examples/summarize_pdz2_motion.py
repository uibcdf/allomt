"""Summarize within-run PDZ2 measurements using only Python's standard library."""

import argparse
import csv
import math
import sys
from itertools import product
from pathlib import Path
from statistics import fmean

from _pdz2_trajectory import RUNS, SYSTEMS

CUTOFFS = ("7 angstrom", "8 angstrom")
OFFSETS = (449, 1349)
FACTORS = (0.5, 2.0)


def read_panel(root):
    systems = tuple(s for pair in SYSTEMS.values() for s in pair)
    with (root / "motion.csv").open(newline="") as stream:
        records = list(csv.DictReader(stream))
    md = {(r["system"], int(r["run"])): r for r in records}
    if len(md) != len(records) or md.keys() != set(product(systems, RUNS)):
        raise ValueError("expected one motion row per run")
    for row in md.values():
        if not all(
            -1 <= float(row[k]) <= 1 for k in ("full", "first", "second", "omit_fit")
        ):
            raise ValueError("invalid trajectory correlation")
    with (root / "stiffness.csv").open(newline="") as stream:
        records = list(csv.DictReader(stream))
    gnm = {
        (
            r["system"],
            int(r["run"]),
            r["cutoff"],
            int(r["offset"]),
            float(r["factor"]),
        ): r
        for r in records
    }
    if len(gnm) != len(records) or gnm.keys() != set(
        product(systems, RUNS, CUTOFFS, OFFSETS, FACTORS)
    ):
        raise ValueError("incomplete or duplicate GNM measurements")
    for key, row in gnm.items():
        if not all(-1 <= float(row[k]) <= 1 for k in ("gnm", "perturbed")):
            raise ValueError("invalid GNM correlation")
        if row["outside_panel"] != "1" or row["contact"] != "0":
            raise ValueError("expected two remote noncontact reporters")
        baseline = gnm[*key[:-1], 0.5]
        if (
            int(row["springs"]) <= 0
            or row["springs"] != baseline["springs"]
            or row["gnm"] != baseline["gnm"]
        ):
            raise ValueError("inconsistent network or baseline")
        if not math.isclose(
            float(row["perturbed"]) - float(row["gnm"]),
            float(row["difference"]),
            abs_tol=1.6e-9,
            rel_tol=0,
        ):
            raise ValueError("inconsistent signed response")
    return md, gnm


def contrasts(root):
    """Form each run's value before comparing groups or omitting runs."""
    md, gnm = read_panel(root)
    for start, arms in SYSTEMS.items():

        def md_panel(column):
            return [[float(md[arm, i][column]) for i in RUNS] for arm in arms]

        def snapshot(cutoff, field, factor, offsets):
            return [
                [
                    fmean(float(gnm[arm, i, cutoff, j, factor][field]) for j in offsets)
                    for i in RUNS
                ]
                for arm in arms
            ]

        def row(method, cutoff, values, first=None, second=None):
            a, b = values
            # The two omissions vary independently between the ten runs per arm.
            low, high = [
                (sum(b) - remove_b - sum(a) + remove_a) / (len(RUNS) - 1)
                for remove_b, remove_a in [(max(b), min(a)), (min(b), max(a))]
            ]

            def difference(pair):
                return "" if pair is None else f"{fmean(pair[1]) - fmean(pair[0]):.9f}"

            return {
                "start": start,
                "method": method,
                "cutoff": cutoff,
                "free": f"{fmean(a):.9f}",
                "peptide": f"{fmean(b):.9f}",
                "contrast": difference(values),
                "early": difference(first),
                "late": difference(second),
                "omit_min": f"{low:.9f}",
                "omit_max": f"{high:.9f}",
            }

        yield row("MD", "", md_panel("full"), md_panel("first"), md_panel("second"))
        yield row("MD omit fit", "", md_panel("omit_fit"))
        for cutoff in CUTOFFS:
            for method, field, factor in (
                ("GNM", "gnm", 0.5),
                ("response x0.5", "difference", 0.5),
                ("response x2", "difference", 2.0),
            ):
                yield row(
                    method,
                    cutoff,
                    snapshot(cutoff, field, factor, OFFSETS),
                    *(snapshot(cutoff, field, factor, [offset]) for offset in OFFSETS),
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "root", type=Path, help="directory with motion.csv and stiffness.csv"
    )
    rows = list(contrasts(parser.parse_args().root))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
