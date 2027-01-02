"""Recheck PKA covariance on independent H and N channel cuts."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from compare_pka_cluster_stability import CONDITIONS, DATA, PAPER, receive_core

import allomt as allo


def run(directory):
    manifest, core, excluded, unrecognized = receive_core(directory)
    analyses = {}
    for index, construct in ((1, "PKA-C"), (2, "PKA-JC")):
        result = allo.compare_chesca_nuclear_clusters(
            allo.NMRShiftContext(
                DATA["doi"],
                construct,
                "300 K",
                "R20 concordant core, construct-specific spectral anchors",
            ),
            conditions=CONDITIONS,
            profiles=tuple(
                allo.NMRShiftProfile(row[0], row[index], DATA["doi"]) for row in core
            ),
            cutoff=0.95,
        )
        fully_evaluable = [
            p
            for p in result.pairs
            if None
            not in (
                p.proton_co_clustered,
                p.nitrogen_co_clustered,
                p.combined_co_clustered,
            )
        ]
        analyses[construct] = {
            "eligible_by_channel": {
                cut.channel: len(core) - len(cut.unresolved) for cut in result.cuts
            },
            "largest_clusters": {
                cut.channel: max(map(len, cut.clusters), default=0)
                for cut in result.cuts
            },
            "fully_evaluable_pairs": len(fully_evaluable),
            "common_nuclear_pairs": sum(
                p.proton_co_clustered and p.nitrogen_co_clustered
                for p in fully_evaluable
            ),
            "combined_only_pairs": sum(
                p.combined_co_clustered
                and not (p.proton_co_clustered and p.nitrogen_co_clustered)
                for p in fully_evaluable
            ),
            "nuclear_only_pairs": sum(
                not p.combined_co_clustered
                and p.proton_co_clustered
                and p.nitrogen_co_clustered
                for p in fully_evaluable
            ),
            "combined_pairs_with_unresolved_channel": sum(
                p.combined_co_clustered is True
                and (p.proton_co_clustered is None or p.nitrogen_co_clustered is None)
                for p in result.pairs
            ),
            "result": asdict(result),
        }
    return {
        "dataset": manifest["doi"],
        "raw_tables": manifest["panels"],
        "concordant_assignments": len(core),
        "excluded_positions": excluded,
        "unrecognized_assignments": unrecognized,
        "analyses": analyses,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--bibtex", required=True, type=Path)
    args = parser.parse_args()
    import ackredit

    with ackredit.session("PKA independent nuclear channels"), allo.attribution():
        for source in (DATA, PAPER):
            ackredit.register_item(**source)
            ackredit.track_item(
                source["id"],
                roles=["data_source"],
                context={"use": "PKA shift tables and construct provenance"},
            )
        results = run(args.inputs)
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
