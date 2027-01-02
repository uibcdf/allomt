"""Test fixed PKA H/N clustering across three predeclared cuts."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from compare_pka_cluster_stability import CONDITIONS, DATA, PAPER, receive_core

import allomt as allo

CUTOFFS = (0.90, 0.95, 0.98)


def run(directory):
    manifest, core, excluded, _ = receive_core(directory)
    analyses = {}
    for i, name in ((1, "PKA-C"), (2, "PKA-JC")):
        reference = allo.compare_chesca_nuclear_clusters(
            allo.NMRShiftContext(
                DATA["doi"],
                name,
                "300 K",
                "R20 concordant core with construct-specific calibration anchors",
            ),
            conditions=CONDITIONS,
            profiles=tuple(allo.NMRShiftProfile(r[0], r[i], DATA["doi"]) for r in core),
        )
        result = allo.assess_chesca_nuclear_thresholds(reference, cutoffs=CUTOFFS)
        analyses[name] = {
            "scenarios": [asdict(row) for row in result.scenarios],
            "persistent_nuclear_pairs": [
                [asdict(r) for r in pair] for pair in result.persistent_nuclear_pairs
            ],
            "reference_coverage": {
                cut.channel: len(core) - len(cut.unresolved) for cut in reference.cuts
            },
            "attribution": result.attribution,
        }
    return {
        "source": manifest["doi"],
        "shared_assignment_count": len(core),
        "excluded_positions": excluded,
        "analysis": analyses,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--bibtex", required=True, type=Path)
    args = parser.parse_args()
    import ackredit

    with ackredit.session("PKA nuclear threshold grid"), allo.attribution():
        for source in (DATA, PAPER):
            ackredit.register_item(**source)
            ackredit.track_item(
                source["id"],
                roles=["data_source"],
                context={"use": "deposited NMR shifts and construct provenance"},
            )
        result = run(args.inputs)
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
