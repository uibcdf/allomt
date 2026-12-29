"""Compare community changes on disjoint PDZ2 samples from #72."""

import argparse
import csv
import hashlib
import sys
from itertools import product
from pathlib import Path

from _pdz2_holdout import (
    CUTOFFS,
    MIN_OCCUPANCY,
    NODES,
    REPORTER,
    RULES,
    SUBSETS,
    SYSTEM_LABELS,
    write_tables,
)
from _pdz2_trajectory import SYSTEMS
from compare_pdz2_motion import CLASSES, partition

import allomt

TIES = ("first", "last")
# The seven exploratory pairs from #71 and the fixed lysine reporters.
TRACKED = {REPORTER, (56, 89)} | {(i, 56) for i in range(6)}


def read_edges(rows):
    """Validate sparse observations before selecting either graph."""
    data = {cutoff: {} for cutoff in CUTOFFS}
    for row in rows:
        cutoff = row["cutoff"]
        pair = (int(row["i"]) - 1, int(row["j"]) - 1)
        if (
            cutoff not in data
            or not 0 <= pair[0] < pair[1] < len(NODES)
            or pair in data[cutoff]
        ):
            raise ValueError("invalid or duplicate contact")
        values = {}
        for part, s in product(SUBSETS, SYSTEM_LABELS):
            occupancy = float(row[f"occupancy_{part}_{s}"])
            weight = float(row[f"weight_{part}_{s}"])
            if not (0 <= occupancy <= 1 and -1 <= weight <= 1):
                raise ValueError("invalid occupancy or weight")
            values[part, s] = (occupancy, weight)
        if max(o for o, _ in values.values()) < MIN_OCCUPANCY:
            raise ValueError("contact never reaches threshold")
        data[cutoff][pair] = values
    low, high = (data[c] for c in CUTOFFS)
    for i in NODES[:-1]:
        if (
            min((o for o, _ in low.get((i, i + 1), {}).values()), default=0)
            < MIN_OCCUPANCY
        ):
            raise ValueError("missing backbone support")
    for pair, values in low.items():
        if pair not in high or any(
            high[pair][key][1] != w or high[pair][key][0] < o
            for key, (o, w) in values.items()
        ):
            raise ValueError("inconsistent nested contacts")
    return data


def models(edges, reference, rule, cutoff, part):
    """Select common contacts from discovery alone or use subset-specific contacts."""
    if rule not in RULES:
        raise ValueError("unknown contact rule")
    frozen = tuple(
        sorted(
            pair
            for pair, values in edges.items()
            if all(values["odd", s][0] >= MIN_OCCUPANCY for s in SYSTEM_LABELS)
        )
    )
    result = {}
    for s in SYSTEM_LABELS:
        contacts = (
            frozen
            if rule == "frozen"
            else tuple(
                sorted(
                    pair
                    for pair, values in edges.items()
                    if values[part, s][0] >= MIN_OCCUPANCY
                )
            )
        )
        matrix = [[float("nan")] * len(NODES) for _ in NODES]
        for i in NODES:
            matrix[i][i] = 1.0
        for i, j in contacts:
            matrix[i][j] = matrix[j][i] = edges[i, j][part, s][1]
        result[s] = allomt.CommunicationModel(
            reference,
            NODES,
            contacts,
            matrix,
            f"{s}, {part} runs, 7QCX fit, {rule} contacts, {cutoff}, occupancy >= {MIN_OCCUPANCY}",
        )
    return result


def classes(change):
    return {pair: name for name in CLASSES for pair in getattr(change, name)}


def compare(panel, rule, transfer, pairs):
    for family, (free, peptide) in SYSTEMS.items():
        for contact_only in (False, True):
            graph = "contacts" if contact_only else "weighted"
            key = dict(rule=rule, start=family, graph=graph)
            result = panel.replication(
                free,
                peptide,
                discovery=["odd"],
                validation=["even"],
                contact_only=contact_only,
            )
            first, second = classes(result.discovery), classes(result.validation)
            for label in CLASSES:
                changes = getattr(result.discovery, label)
                transfer.append(
                    dict(
                        **key,
                        discovery=label,
                        total=len(changes),
                        **{
                            name: sum(second[p] == name for p in changes)
                            for name in CLASSES
                        },
                    )
                )
            directed = set(
                result.candidates
                + result.validation.joined
                + result.validation.separated
            )
            for i, j in sorted(directed | (TRACKED & first.keys())):
                pairs.append(
                    dict(
                        **key,
                        i=i + 1,
                        j=j + 1,
                        discovery=first[i, j],
                        validation=second[i, j],
                    )
                )


def replay(path, recording=False):
    import networkx as nx

    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    reference = allomt.ReceptorContext(
        "PDZ2 split edges sha256 " + digest, "96 receptor CA", NODES
    )
    with path.open(newline="") as stream:
        data = read_edges(csv.DictReader(stream))
    partitions, transfer, pairs = [], [], []
    for rule in RULES:
        runs = []
        for part, cutoff in product(SUBSETS, CUTOFFS):
            print(rule, part, cutoff, file=sys.stderr, flush=True)
            inputs = models(data[cutoff], reference, rule, cutoff, part)
            for tie in TIES:
                comp = allomt.compare_violin_communities(
                    inputs,
                    reference=reference,
                    graph_backend=nx,
                    tie_break=tie,
                )
                runs.append(allomt.ViolinRun(part, cutoff, comp))
                for config in comp.configurations:
                    for graph, view in (
                        ("weighted", config.weighted),
                        ("contacts", config.contact_only),
                    ):
                        partitions.append(
                            dict(
                                rule=rule,
                                subset=part,
                                graph=graph,
                                **partition(cutoff, tie, config.label, view),
                            )
                        )
        panel = allomt.assess_violin_consensus(runs)
        if recording and any(
            x.attribution["status"] != "recorded"
            for x in (panel, *(r.comparison for r in runs))
        ):
            raise RuntimeError("missing graph credit")
        compare(panel, rule, transfer, pairs)
    if recording:
        import ackredit

        with ackredit.scope("pdz2_holdout.communities"):
            key = "sha256:" + digest
            ackredit.register_item(
                id=key,
                type="dataset",
                title="AlloMT PDZ2 disjoint run subsets",
                url="https://git.uibcdf.org/MolI/allomt/issues/72",
            )
            ackredit.track_item(
                key,
                roles=["data_source"],
                context={"use": "odd and even occupancies and signed weights"},
            )
    return dict(partitions=partitions, transfer=transfer, pairs=pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edges", type=Path)
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    args.output.mkdir()
    if args.bibtex:
        import ackredit

        with ackredit.session("PDZ2 holdout"), allomt.attribution():
            result = replay(args.edges, True)
            bib = ackredit.get_attribution().report("bibtex")
        (args.output / "communities.bib").write_text(bib, encoding="utf-8")
    else:
        result = replay(args.edges)
    write_tables(args.output, result)


if __name__ == "__main__":
    main()
