"""Replay PDZ2 violin communities on stored, shared motion edges."""

import argparse
import csv
import hashlib
import math
import sys
from itertools import product
from pathlib import Path

from _pdz2_trajectory import SYSTEMS

import allomt

CUTOFFS = ("7 angstrom", "8 angstrom")
LABELS = tuple(s for pair in SYSTEMS.values() for s in pair)
NODES = tuple(range(96))
REPORTER = (37, 71)
CLASSES = ("joined", "separated", "unchanged", "intermittent", "opposed", "incomplete")


def models(rows, reference):
    """Read the common graph. Missing noncontact correlations stay undefined."""
    edges = {c: {} for c in CUTOFFS}
    for row in rows:
        cutoff = row["cutoff"]
        a, b = int(row["i"]) - 1, int(row["j"]) - 1
        values = {s: float(row[s]) for s in LABELS}
        if (
            cutoff not in edges
            or not 0 <= a < b < len(NODES)
            or (a, b) in edges[cutoff]
            or not 0.75 <= float(row["min_occupancy"]) <= 1
            or not all(-1 <= v <= 1 for v in values.values())
        ):
            raise ValueError("inconsistent PDZ2 contact")
        edges[cutoff][a, b] = values
    low, high = (edges[c] for c in CUTOFFS)
    if not all((i, i + 1) in low for i in NODES[:-1]) or any(
        high.get(k) != v for k, v in low.items()
    ):
        raise ValueError(
            "require the full backbone and nested edges with identical correlations"
        )
    panels = {}
    for cutoff, pairs in edges.items():
        panel = {}
        for label in LABELS:
            matrix = [[math.nan] * len(NODES) for _ in NODES]
            for i in NODES:
                matrix[i][i] = 1.0
            for (i, j), values in pairs.items():
                matrix[i][j] = matrix[j][i] = values[label]
            panel[label] = allomt.CommunicationModel(
                reference,
                NODES,
                tuple(sorted(pairs)),
                matrix,
                f"{label}, 10 equal runs, fit to 7QCX, shared contacts at {cutoff} with mean occupancy >= 0.75",
            )
        panels[cutoff] = panel
    return panels


def partition(cutoff, tie, label, graph):
    if len(graph.levels[0].communities) != 1:
        raise ValueError("expected connected PDZ2 graph")
    selected = graph.selected
    groups = {
        atom: i for i, group in enumerate(selected.communities, 1) for atom in group
    }
    return dict(
        cutoff=cutoff,
        tie=tie,
        system=label,
        edges=len(graph.removals),
        communities=len(selected.communities),
        modularity=f"{selected.modularity:.9f}",
        lysines_together=int(groups[REPORTER[0]] == groups[REPORTER[1]]),
        membership=" ".join(str(groups[i]) for i in NODES),
    )


def comparisons(panels, reference, recording=False):
    import networkx as nx

    runs, partitions = [], []
    for cutoff, tie in product(CUTOFFS, ("first", "last")):
        print("Comparing", cutoff, tie, file=sys.stderr, flush=True)
        result = allomt.compare_violin_communities(
            panels[cutoff], reference=reference, graph_backend=nx, tie_break=tie
        )
        runs.append(allomt.ViolinRun("mean of run correlations", cutoff, result))
        control = result.configurations[0].contact_only
        partitions.append(partition(cutoff, tie, "contacts", control))
        for row in result.configurations:
            if row.contact_only != control:
                raise ValueError("changed contact control across conditions")
            partitions.append(partition(cutoff, tie, row.label, row.weighted))

    consensus = allomt.assess_violin_consensus(runs)
    if recording and any(
        r.attribution["status"] != "recorded"
        for r in [consensus, *(run.comparison for run in runs)]
    ):
        raise RuntimeError("missing community attribution")
    counts = []
    directed = {}
    for family, (free, peptide) in SYSTEMS.items():
        if len(
            consensus.changes(free, peptide, contact_only=True).unchanged
        ) != math.comb(len(NODES), 2):
            raise ValueError("a contact-only condition comparison changed")
        changes = consensus.changes(free, peptide)
        counts.append(
            {
                "start": family,
                **{name: len(getattr(changes, name)) for name in CLASSES},
                "lysines": next(
                    name for name in CLASSES if REPORTER in getattr(changes, name)
                ),
            }
        )
        directed[family] = {
            pair: name
            for name in ("joined", "separated")
            for pair in getattr(changes, name)
        }
    shared = [
        {
            "i": a + 1,
            "j": b + 1,
            **{family: d.get((a, b), "") for family, d in directed.items()},
        }
        for a, b in sorted(set.union(*(set(d) for d in directed.values())))
    ]
    return {"partitions": partitions, "consensus": counts, "unanimous": shared}


def replay(path, recording=False):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    reference = allomt.ReceptorContext(
        "PDZ2 edges sha256 " + digest, "receptor C-alpha", NODES
    )
    with path.open(newline="") as stream:
        panels = models(csv.DictReader(stream), reference)
    results = comparisons(panels, reference, recording)
    if recording:
        import ackredit

        with ackredit.scope("pdz2_motion.communities"):
            key = "sha256:" + digest
            ackredit.register_item(
                id=key,
                type="dataset",
                title="AlloMT PDZ2 shared motion edges",
                url="https://git.uibcdf.org/MolI/allomt/issues/71",
            )
            ackredit.track_item(
                key,
                roles=["data_source"],
                context={"use": "signed edge weights and common contact graph"},
            )
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edges", type=Path)
    parser.add_argument("output", type=Path, help="new directory for graph tables")
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    args.output.mkdir()
    if args.bibtex:
        import ackredit

        with ackredit.session("PDZ2 communities"), allomt.attribution():
            results = replay(args.edges, True)
            bib = ackredit.get_attribution().report("bibtex")
        (args.output / "communities.bib").write_text(bib, encoding="utf-8")
    else:
        results = replay(args.edges)
    for name, rows in results.items():
        with (args.output / f"{name}.csv").open("x", newline="") as stream:
            fields = rows[0] if rows else ("i", "j", *SYSTEMS)
            writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
