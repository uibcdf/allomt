"""Summarize matched perturbations or community changes from the #72 tables."""

import argparse
import csv
import math
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path
from statistics import fmean

from _pdz2_holdout import (
    CUTOFFS,
    FACTORS,
    NODES,
    OFFSETS,
    RULES,
    SYSTEM_LABELS,
    TARGET,
    match_controls,
)
from _pdz2_trajectory import RUNS, SYSTEMS


def read_matches(root):
    features = defaultdict(dict)
    expected = set(product(SYSTEM_LABELS, RUNS, OFFSETS))
    with (root / "controls.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key = row["system"], int(row["run"]), int(row["offset"])
            site = int(row["residue"]) - 1
            a, b = float(row["d38"]), float(row["d72"])
            n, m = int(row["degree7"]), int(row["degree8"])
            if (
                key not in expected
                or site not in NODES
                or site in features[key]
                or row["unit"] != "angstrom"
                or not all(math.isfinite(v) and v > 8 for v in (a, b))
                or not 0 < n <= m < len(NODES)
            ):
                raise ValueError("invalid geometry or residue")
            features[key][site] = (a, b, n, m)
    if features.keys() != expected or any(TARGET not in f for f in features.values()):
        raise ValueError("missing snapshot or target")
    matches = {}
    for key, sites in features.items():
        ordered = match_controls(sites)
        if set(ordered) != sites.keys() - {TARGET}:
            raise ValueError("ineligible control")
        matches[key] = ordered[0] + 1 if ordered else None
    return matches


def observations(root):
    matches = read_matches(root)
    responses = {}
    with (root / "responses.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key = row["system"], int(row["run"]), int(row["offset"])
            cell = key, row["cutoff"], float(row["factor"])
            if key not in matches or cell in responses:
                raise ValueError("unknown or duplicate observation")
            site = matches[key]
            val9 = float(row["val9"])
            response = float(row["response"]) if row["response"] else None
            if (
                row["control"] != ("" if site is None else str(site))
                or (site is None) != (response is None)
                or not -2 <= val9 <= 2
                or (response is not None and not -2 <= response <= 2)
            ):
                raise ValueError("invalid response or control assignment")
            responses[cell] = (val9, response)
    if responses.keys() != set(product(matches, CUTOFFS, FACTORS)):
        raise ValueError("incomplete perturbation panel")
    return responses


def summarize(root):
    responses = observations(root)
    for label, cutoff, factor in product((*SYSTEM_LABELS, "all"), CUTOFFS, FACTORS):
        runs = defaultdict(list)
        for ((system, run, _), c, f), (val9, control) in responses.items():
            if (
                label in ("all", system)
                and (cutoff, factor) == (c, f)
                and control is not None
            ):
                runs[system, run].append((val9, control))
        pairs = [pair for group in runs.values() for pair in group]

        def average(index, *, magnitude=False):
            if not runs:
                return ""
            values = [
                fmean(abs(p[index]) if magnitude else p[index] for p in group)
                for group in runs.values()
            ]
            return f"{fmean(values):.9f}"

        yield dict(
            system=label,
            cutoff=cutoff,
            factor=factor,
            runs=len(runs),
            snapshots=len(pairs),
            larger=sum(abs(x) > abs(y) for x, y in pairs),
            tied=sum(abs(x) == abs(y) for x, y in pairs),
            opposite=sum(x * y < 0 for x, y in pairs),
            val9=average(0),
            control=average(1),
            abs_val9=average(0, magnitude=True),
            abs_control=average(1, magnitude=True),
        )


def communities(root):
    """Reduce each six-by-six transfer table to the fate of discovery changes."""
    directed = ("joined", "separated")
    other = ("unchanged", "intermittent", "opposed", "incomplete")
    classes = directed + other
    panels = defaultdict(dict)
    with (root / "transfer.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key = row["rule"], row["start"], row["graph"]
            label = row["discovery"]
            counts = {name: int(row[name]) for name in classes}
            if (
                label in panels[key]
                or min(counts.values()) < 0
                or sum(counts.values()) != int(row["total"])
            ):
                raise ValueError("invalid discovery counts")
            panels[key][label] = counts
    keys = tuple(product(RULES, SYSTEMS, ("weighted", "contacts")))
    if panels.keys() != set(keys):
        raise ValueError("expected both graphs for every rule and starting family")
    for key in keys:
        m = panels[key]
        if m.keys() != set(classes) or sum(
            sum(r.values()) for r in m.values()
        ) != math.comb(len(NODES), 2):
            raise ValueError("incomplete transfer matrix")
        yield dict(
            rule=key[0],
            start=key[1],
            graph=key[2],
            candidates=sum(sum(m[k].values()) for k in directed),
            repeated=sum(m[k][k] for k in directed),
            reversed=m["joined"]["separated"] + m["separated"]["joined"],
            **{c: sum(m[k][c] for k in directed) for c in other},
            validation_only=sum(m[k][d] for k, d in product(other, directed)),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", type=Path)
    parser.add_argument(
        "--communities", action="store_true", help="summarize transfer.csv"
    )
    args = parser.parse_args()
    rows = list(
        communities(args.tables) if args.communities else summarize(args.tables)
    )
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
