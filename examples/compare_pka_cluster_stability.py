"""Compare clustering on the concordant subset of the pinned PKA deposit."""

import argparse
import json
from collections import Counter
from dataclasses import asdict
from pathlib import Path

from _conformer_sources import verify_digest
from compare_pka_nmr_panel import CONDITIONS, DATA, MANIFEST, PAPER, parse_table

import allomt as allo

SHORT_TO_FULL = 55


def concordant_core(wt, short, full):
    """Audit alignments on PKA core numbering and exact duplicated JC shifts."""
    names = []
    for panel in (wt, short, full):
        by_position = {}
        for table in panel:
            for number, amino in table:
                by_position.setdefault(number, set()).add(amino)
        names.append(by_position)
    reasons, shared = [], []
    for number in sorted(names[0].keys() | names[1].keys()):
        if number <= 14:
            reasons.append((number, "replaced_n_terminus"))
            continue
        identities = tuple(
            axis.get(position, set())
            for axis, position in zip(
                names, (number, number, number + SHORT_TO_FULL), strict=True
            )
        )
        if any(len(values) > 1 for values in identities):
            reasons.append((number, "conflicting_assignment"))
            continue
        if not all(identities):
            reasons.append((number, "missing_identity"))
            continue
        if not identities[0] == identities[1] == identities[2]:
            reasons.append((number, "identity_mismatch"))
            continue
        amino = next(iter(identities[0]))
        key, mapped = (number, amino), (number + SHORT_TO_FULL, amino)
        profiles = [
            tuple(table.get(k) for table in panel)
            for panel, k in ((wt, key), (short, key), (full, mapped))
        ]
        if any(None in profile for profile in profiles):
            reasons.append((number, "incomplete_panel"))
        elif profiles[1] != profiles[2]:
            reasons.append((number, "inconsistent_jc_shifts"))
        else:
            shared.append(
                (allo.ResidueIdentity("A", str(number), amino), *profiles[:2])
            )
    return shared, reasons


def receive_core(directory):
    """Load the hash-verified R20 assignment axis without executing clustering."""
    manifest = json.loads(MANIFEST.read_text())
    panels = {}
    rejected = {}
    for panel, entries in manifest["panels"].items():
        tables = []
        for row in entries:
            file = directory / row["path"]
            verify_digest(file, row["sha256"])
            values, excluded = parse_table(file)
            tables.append(values)
            rejected[row["path"]] = excluded
        panels[panel] = tables
    core, exclusions = concordant_core(
        *(panels[name] for name in ("C_1-350", "JC_18-404", "JC_1-404"))
    )
    return manifest, core, exclusions, rejected


def compare(directory):
    manifest, core, exclusions, rejected = receive_core(directory)
    results = {}
    cluster_axes = []
    for position, name in ((1, "PKA-C"), (2, "PKA-JC")):
        profiles = tuple(
            allo.NMRShiftProfile(row[0], row[position], DATA["doi"]) for row in core
        )
        context = allo.NMRShiftContext(
            DATA["doi"],
            name,
            "300 K, 4 conditions",
            "provisional common core with exact alternate JC agreement and distinct alignment anchors",
        )
        single = allo.analyze_chesca_correlations(
            context, conditions=CONDITIONS, profiles=profiles
        )
        complete = allo.cluster_chesca_complete_linkage(single)
        stability = allo.assess_chesca_cluster_sensitivity(complete)
        cluster_axes.append({r for cluster in complete.clusters for r in cluster})
        results[name] = {
            "single_clusters": [[asdict(r) for r in c] for c in single.clusters],
            "complete_clusters": [[asdict(r) for r in c] for c in complete.clusters],
            "largest_single": max(map(len, single.clusters), default=0),
            "largest_complete": max(map(len, complete.clusters), default=0),
            "full_cluster_pairs": len(stability.pairs),
            "full_support_pairs": sum(
                p.co_clustered == p.evaluable == len(CONDITIONS)
                for p in stability.pairs
            ),
            "deletions": [asdict(row) for row in stability.deletions],
            "pair_support": [asdict(row) for row in stability.pairs],
            "eligible": len(profiles) - len(single.excluded),
            "excluded_after_shift_screen": [
                (asdict(r), reason) for r, reason in single.excluded
            ],
            "method_attribution": [
                x.attribution for x in (single, complete, stability)
            ],
        }
    if cluster_axes[0] != cluster_axes[1]:
        raise ValueError(
            "the two panels have different eligible residue axes after the shift screen"
        )
    return {
        "source": manifest["doi"],
        "rule": "MolI/allomt#97 comment 23941",
        "admitted": [asdict(row[0]) for row in core],
        "exclusions": exclusions,
        "exclusion_summary": dict(Counter(reason for _, reason in exclusions)),
        "unrecognized_assignments": rejected,
        "models": results,
        "limits": "Provisional common core under the published insertion relation and exact agreement of duplicated JC tables. The complete subset may be biased by assignment coverage. Distinct alignment anchors and lack of independent activity labels remain.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--bibtex", required=True, type=Path)
    args = parser.parse_args()
    import ackredit

    with ackredit.session("PKA common-core cluster sensitivity"), allo.attribution():
        for source in (DATA, PAPER):
            ackredit.register_item(**source)
            ackredit.track_item(
                source["id"],
                roles=["data_source"],
                context={"use": "deposited shift tables and construct numbering"},
            )
        result = compare(args.inputs)
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
