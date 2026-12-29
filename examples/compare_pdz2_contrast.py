"""Compare PDZ2 split maps and enumerate the lysine check from portable tables."""

import argparse
import csv
import hashlib
from decimal import Decimal
from itertools import combinations, product
from pathlib import Path

from _pdz2_contrast import HALVES, KEYS, PAIRS, SPLITS, contacts, read_motion, selected
from _pdz2_holdout import CUTOFFS, NODES, REPORTER, SYSTEM_LABELS, write_tables
from _pdz2_trajectory import RUNS, SYSTEMS

import allomt

TIES = ("first", "last")
REFERENCE = allomt.ReceptorContext(
    "PDZ2 C-alpha, #74, 7QCX ordering", "receptor", NODES
)


def read_partitions(motion, prior, path):
    """Read the #72 frozen panel and the new panels. Require full weighted support."""
    maps, controls = {}, {}
    counts = {
        (s, c): len(contacts(panel, c)) for s, panel in motion.items() for c in CUTOFFS
    }
    for old, source in ((True, prior), (False, path)):
        with source.open(newline="") as f:
            for row in csv.DictReader(f):
                if old and row["rule"] != "frozen":
                    continue
                split = "odd" if old else row["split"]
                half = (
                    {"odd": "A", "even": "B"}[row["subset"]] if old else row["subset"]
                )
                cutoff, tie, system = row["cutoff"], row["tie"], row["system"]
                control = (row["graph"] == "contacts") if old else system == "contacts"
                if (
                    (not old and split == "odd")
                    or tie not in TIES
                    or int(row["edges"]) != counts.get((split, cutoff))
                    or (old and row["graph"] not in ("weighted", "contacts"))
                ):
                    raise ValueError("inconsistent partition source or edge support")
                groups = tuple(map(int, row["membership"].split()))
                if (
                    len(groups) != len(NODES)
                    or set(groups) != set(range(1, int(row["communities"]) + 1))
                    or int(row["lysines_together"])
                    != (groups[REPORTER[0]] == groups[REPORTER[1]])
                ):
                    raise ValueError("inconsistent membership")
                key = (split, cutoff, tie, half, system)
                dest = controls if control else maps
                if key in dest:
                    raise ValueError("duplicate partition")
                dest[key] = groups
    if maps.keys() != set(product(SPLITS, CUTOFFS, TIES, HALVES, SYSTEM_LABELS)):
        raise ValueError("incomplete partition panel")
    expected = set()
    for s, c, t in product(SPLITS, CUTOFFS, TIES):
        keys = [
            (s, c, t, h, label)
            for h, label in (KEYS if s == "odd" else (("both", "contacts"),))
        ]
        expected.update(keys)
        if len({controls.get(k) for k in keys}) != 1:
            raise ValueError("inconsistent unit-contact control")
    if controls.keys() != expected:
        raise ValueError("incomplete unit-contact controls")
    return maps


def variation(motion, maps, recording=False):
    """Evaluate each continuous map once, regardless of the graph tie orders."""
    for split, family in product(SPLITS, SYSTEMS):
        panel = motion[split]

        def score(pairs, observable, scope, cutoff="", tie=""):
            def samples(system):
                result = []
                for half in HALVES:
                    if observable == "coassignment":
                        groups = maps[split, cutoff, tie, half, system]
                        values = {(i, j): groups[i] == groups[j] for i, j in pairs}
                    else:
                        values = {p: panel[p][1][half, system] for p in pairs}
                    runs = tuple(f"{system} {r}" for r in selected(split, half))
                    result.append(allomt.PairMapSample(runs, values))
                return result

            result = allomt.compare_pair_variation(
                *(samples(s) for s in SYSTEMS[family]),
                reference=REFERENCE,
                observable=observable,
                provenance=f"{family} free to peptide, {split} split, {scope} {cutoff} {tie}".strip(),
            )
            if recording and result.attribution["status"] != "recorded":
                raise RuntimeError("missing distance credit")
            return dict(
                split=split,
                start=family,
                scope=scope,
                cutoff=cutoff,
                tie=tie,
                observable=observable,
                pairs=result.n_pairs,
                **{
                    k: f"{getattr(result, k):.12f}"
                    for k in (
                        "within_before",
                        "within_after",
                        "within",
                        "between",
                        "direct",
                        "swapped",
                        "excess",
                    )
                },
            )

        for observable in ("signed", "magnitude"):
            yield score(PAIRS, observable, "all")
        for cutoff in CUTOFFS:
            edges = contacts(panel, cutoff)
            for observable in ("signed", "magnitude"):
                yield score(edges, observable, "edges", cutoff)
            for tie in TIES:
                yield score(PAIRS, "coassignment", "all", cutoff, tie)
                yield score(edges, "coassignment", "edges", cutoff, tie)


def reporter(path):
    """Exact balanced assignments on #71's nine-decimal, within-run correlations."""
    values = {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            key = row["system"], int(row["run"])
            v = Decimal(row["full"])
            if (
                not v.is_finite()
                or abs(v) > 1
                or v.as_tuple().exponent != -9
                or key in values
            ):
                raise ValueError("expected distinct nine-decimal correlations")
            values[key] = int(v * 10**9)
    if values.keys() != set(product(SYSTEM_LABELS, RUNS)):
        raise ValueError("incomplete reporter panel")

    def balanced(system):
        total = sum(values[system, i] for i in RUNS)
        for ids in combinations(RUNS, 5):
            a = sum(values[system, i] for i in ids)
            yield ids, a, total - a

    for name, (free, pep) in SYSTEMS.items():
        decreases = both = ties = n = 0
        low, high = 10**12, -(10**12)
        for (ids, a, b), (_, c, d) in product(balanced(free), balanced(pep)):
            # Dropping the simultaneous complement avoids counting each split twice.
            if 1 not in ids:
                continue
            n += 1
            deltas = (c - a, d - b, c - b, d - a)
            decreases += int(c < a and d < b)
            both += int(max(deltas) < 0)
            ties += int(0 in deltas)
            low, high = min(low, *deltas), max(high, *deltas)
        yield dict(
            start=name,
            splits=n,
            both_decrease=decreases,
            all_four_decrease=both,
            any_tie=ties,
            minimum=f"{low / 5e9:.10f}",
            maximum=f"{high / 5e9:.10f}",
        )


def compare(root, recording=False):
    current = root / "pdz2_contrast"
    inputs = [
        (current / "motion.csv.gz", "AlloMT PDZ2 balanced motion samples", 74),
        (
            root / "pdz2_holdout/partitions.csv",
            "AlloMT PDZ2 withheld-run partitions",
            72,
        ),
        (current / "partitions.csv", "AlloMT PDZ2 additional partitions", 74),
        (root / "pdz2_motion/motion.csv", "AlloMT PDZ2 lysine correlations by run", 71),
    ]
    motion = read_motion(inputs[0][0])
    maps = read_partitions(motion, inputs[1][0], inputs[2][0])
    reporters = list(reporter(inputs[3][0]))
    scores = list(variation(motion, maps, recording))
    if recording:
        import ackredit

        with ackredit.scope("pdz2_contrast.compare"):
            for path, title, issue in inputs:
                key = "sha256:" + hashlib.sha256(path.read_bytes()).hexdigest()
                ackredit.register_item(
                    id=key,
                    type="dataset",
                    title=title,
                    url=f"https://git.uibcdf.org/MolI/allomt/issues/{issue}",
                )
                ackredit.track_item(key, roles=["data_source"], context={"use": title})
    return dict(variation=scores, reporter=reporters)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "root", type=Path, help="root containing the three PDZ2 table directories"
    )
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    args.output.mkdir()
    if args.bibtex:
        import ackredit

        with ackredit.session("PDZ2 contrasts"), allomt.attribution():
            results = compare(args.root, True)
            bib = ackredit.get_attribution().report("bibtex")
        (args.output / "contrast.bib").write_text(bib, encoding="utf-8")
    else:
        results = compare(args.root)
    write_tables(args.output, results)


if __name__ == "__main__":
    main()
