"""Measure signed PDZ2 motion across three predeclared balanced splits."""

import argparse
import csv
import gzip
import io
from itertools import product
from pathlib import Path

from _pdz2_contrast import KEYS, PAIRS, SPLITS, selected
from _pdz2_holdout import CUTOFFS, MIN_OCCUPANCY, NODES, SYSTEM_LABELS
from _pdz2_trajectory import RUNS
from measure_pdz2_holdout import collect
from measure_pdz2_motion import REFERENCE, credit

import allomt


def observations(samples, recording=False):
    """Use A alone for topology. Each side supplies its own correlations."""
    lookup = {}
    for (cutoff, system, _), runs in samples.items():
        for run in runs:
            key = (cutoff, system, run.label)
            if tuple(run.node_atoms) != NODES:
                raise ValueError("unexpected PDZ2 atom order")
            if key in lookup:
                raise ValueError("duplicate trajectory")
            lookup[key] = run
    if lookup.keys() != {
        (cutoff, system, f"{system} {i}")
        for cutoff, system, i in product(CUTOFFS, SYSTEM_LABELS, RUNS)
    }:
        raise ValueError("incomplete trajectory panel")

    for split in SPLITS:
        weights = {}
        shared = {}
        for cutoff in CUTOFFS:
            support = []
            for half, system in KEYS:
                # Covariance is independent of the contact cutoff.
                if half == "B" and cutoff != CUTOFFS[0]:
                    continue
                runs = [
                    lookup[cutoff, system, f"{system} {i}"]
                    for i in selected(split, half)
                ]
                network = allomt.build_motion_network(
                    runs,
                    reference=REFERENCE,
                    min_contact_fraction=MIN_OCCUPANCY,
                    provenance=f"{system}, 7QCX fit, {split} {half}, {cutoff}",
                )
                if recording and network.attribution["status"] != "recorded":
                    raise RuntimeError("motion credit missing")
                if half == "A":
                    support.append(set(network.model.contacts))
                if cutoff == CUTOFFS[0]:
                    weights[half, system] = network.model.correlations
            if len(support) != len(SYSTEM_LABELS):
                raise ValueError("incomplete contact panel")
            shared[cutoff] = set.intersection(*support)
        if not shared[CUTOFFS[0]] <= shared[CUTOFFS[1]]:
            raise ValueError("non-nested contact supports")
        for i, j in PAIRS:
            first = next((c for c in CUTOFFS if (i, j) in shared[c]), "")
            yield (split, i + 1, j + 1, first, *(weights[k][i][j] for k in KEYS))


def measure(root, pdb, path, recording=False):
    samples, _, _ = collect(root, pdb)
    with (
        path.open("xb") as output,
        gzip.GzipFile(filename="", fileobj=output, mode="wb", mtime=0) as compressed,
        io.TextIOWrapper(compressed, encoding="utf-8", newline="") as text,
    ):
        writer = csv.writer(text, lineterminator="\n")
        writer.writerow(
            ("split", "i", "j", "first_cutoff", *("_".join(k) for k in KEYS))
        )
        writer.writerows(observations(samples, recording))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("structures", type=Path)
    parser.add_argument("output", type=Path, help="new directory for motion.csv.gz")
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    args.output.mkdir()
    path = args.output / "motion.csv.gz"
    if args.bibtex:
        import ackredit

        with ackredit.session("PDZ2 motion samples"), allomt.attribution():
            measure(args.root, args.structures, path, True)
            credit(ackredit)
            bib = ackredit.get_attribution().report("bibtex")
        (args.output / "motion.bib").write_text(bib, encoding="utf-8")
    else:
        measure(args.root, args.structures, path)


if __name__ == "__main__":
    main()
