"""Design shared by the #74 coordinate, partition and comparison replays."""

import csv
import gzip
from itertools import combinations, product

from _pdz2_holdout import CUTOFFS, NODES, SYSTEM_LABELS
from _pdz2_trajectory import RUNS

SPLITS = {
    "odd": (1, 3, 5, 7, 9),
    "first": (1, 2, 3, 4, 5),
    "staggered": (1, 2, 5, 6, 9),
}
HALVES = ("A", "B")
KEYS = tuple(product(HALVES, SYSTEM_LABELS))
PAIRS = tuple(combinations(NODES, 2))


def selected(split, half):
    if half not in HALVES:
        raise ValueError("unknown subset")
    return tuple(i for i in RUNS if (i in SPLITS[split]) == (half == "A"))


def read_motion(path):
    """Read the full upper triangles in projected atom indices."""
    result = {s: {} for s in SPLITS}
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            split = row["split"]
            pair = (int(row["i"]) - 1, int(row["j"]) - 1)
            support = row["first_cutoff"]
            values = {key: float(row["_".join(key)]) for key in KEYS}
            if (
                split not in result
                or pair in result[split]
                or support not in ("", *CUTOFFS)
                or not all(-1 <= v <= 1 for v in values.values())
            ):
                raise ValueError("invalid motion record")
            result[split][pair] = (support, values)
    for panel in result.values():
        if panel.keys() != set(PAIRS) or any(
            panel[i, i + 1][0] != CUTOFFS[0] for i in NODES[:-1]
        ):
            raise ValueError("incomplete motion triangle or backbone")
    for pair, system in product(PAIRS, SYSTEM_LABELS):
        totals = [
            sum(panel[pair][1][h, system] for h in HALVES) for panel in result.values()
        ]
        if max(totals) - min(totals) > 1e-14:
            raise ValueError("inconsistent pooled correlations across splits")
    return result


def contacts(panel, cutoff):
    accepted = CUTOFFS[: CUTOFFS.index(cutoff) + 1]
    return tuple(pair for pair in PAIRS if panel[pair][0] in accepted)
