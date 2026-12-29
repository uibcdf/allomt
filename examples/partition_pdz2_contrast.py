"""Build the two new frozen-topology PDZ2 splits. The odd split comes from #72."""

import argparse
import hashlib
import sys
from itertools import product
from pathlib import Path

from _pdz2_contrast import HALVES, SPLITS, contacts, read_motion
from _pdz2_holdout import CUTOFFS, NODES, SYSTEM_LABELS, write_tables
from compare_pdz2_motion import partition

import allomt


def partitions(path, recording=False):
    import networkx as nx

    samples = read_motion(path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    ref = allomt.ReceptorContext(
        "PDZ2 split correlations sha256 " + digest, "receptor CA", NODES
    )
    rows = []
    for split in SPLITS:
        if split == "odd":
            continue
        panel = samples[split]
        controls = {}
        for half, cutoff in product(HALVES, CUTOFFS):
            print(split, half, cutoff, file=sys.stderr, flush=True)
            edges = contacts(panel, cutoff)
            models = {}
            for label in SYSTEM_LABELS:
                matrix = [[float("nan")] * len(NODES) for _ in NODES]
                for i in NODES:
                    matrix[i][i] = 1.0
                for i, j in edges:
                    matrix[i][j] = matrix[j][i] = panel[i, j][1][half, label]
                models[label] = allomt.CommunicationModel(
                    ref,
                    NODES,
                    edges,
                    matrix,
                    f"{label}, {split} {half}, 7QCX fit, {cutoff}, shared 75% contacts from A",
                )
            for tie in ("first", "last"):
                result = allomt.compare_violin_communities(
                    models, reference=ref, graph_backend=nx, tie_break=tie
                )
                if recording and result.attribution["status"] != "recorded":
                    raise RuntimeError("missing graph credit")
                for config in result.configurations:
                    control = controls.setdefault((cutoff, tie), config.contact_only)
                    if control != config.contact_only:
                        raise ValueError("frozen contact control changed")
                    rows.append(
                        dict(
                            split=split,
                            subset=half,
                            **partition(cutoff, tie, config.label, config.weighted),
                        )
                    )
        for (cutoff, tie), control in controls.items():
            rows.append(
                dict(
                    split=split,
                    subset="both",
                    **partition(cutoff, tie, "contacts", control),
                )
            )
    if recording:
        import ackredit

        with ackredit.scope("pdz2_contrast.graphs"):
            key = "sha256:" + digest
            ackredit.register_item(
                id=key,
                type="dataset",
                title="AlloMT PDZ2 balanced motion samples",
                url="https://git.uibcdf.org/MolI/allomt/issues/74",
            )
            ackredit.track_item(
                key,
                roles=["data_source"],
                context={"use": "frozen contacts and signed correlations"},
            )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("motion", type=Path)
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    args.output.mkdir()
    if args.bibtex:
        import ackredit

        with ackredit.session("PDZ2 frozen maps"), allomt.attribution():
            rows = partitions(args.motion, True)
            bib = ackredit.get_attribution().report("bibtex")
        (args.output / "partitions.bib").write_text(bib, encoding="utf-8")
    else:
        rows = partitions(args.motion)
    write_tables(args.output, {"partitions": rows})


if __name__ == "__main__":
    main()
