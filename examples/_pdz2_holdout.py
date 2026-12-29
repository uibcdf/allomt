"""Shared table conventions for the predefined PDZ2 holdout in #72."""

import csv

from _pdz2_trajectory import SYSTEMS

CUTOFFS = ("7 angstrom", "8 angstrom")
RULES = ("frozen", "local")
SUBSETS = ("odd", "even")
SYSTEM_LABELS = tuple(s for pair in SYSTEMS.values() for s in pair)
NODES = tuple(range(96))
REPORTER = (37, 71)
TARGET = 8
OFFSETS = (449, 1349)
FACTORS = (0.5, 2.0)
MIN_OCCUPANCY = 0.75


def subset(run):
    return "odd" if run % 2 else "even"


def write_tables(folder, tables):
    for name, rows in tables.items():
        with (folder / f"{name}.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


def match_controls(features):
    """Order other sites by geometry and connectivity before any GNM response."""
    target = features[TARGET]
    if min(target[:2]) <= 8:
        raise ValueError("Val9 must be remote from both lysines")
    scores = []
    for site, values in features.items():
        if abs(site - TARGET) <= 2 or min(values[:2]) <= 8:
            continue
        delta = [
            (a - b) / tol
            for a, b, tol in zip(values, target, (3, 3, 2, 2), strict=True)
        ]
        if all(abs(d) <= 1 for d in delta):
            scores.append((sum(d * d for d in delta), site))
    return [site for _, site in sorted(scores)]
