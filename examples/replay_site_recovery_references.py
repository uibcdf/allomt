"""Compare two definitions of the 1SUX BTS site on one frozen 1TCD ranking."""

import argparse
import json
from collections import Counter
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

from allomt import (
    DesignAnalysis,
    DesignCandidate,
    ReceptorContext,
    ReferenceMapping,
    evaluate_site_recovery,
)

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PANEL_SHA = "2a8f87e0c452b36d04b29302c172d9bad6de34101a198b2ca02b6cfcb4faab32"
_CANDIDATES_SHA = "9350bd37ffceaa42007f89818e4293aa55daffcec8dbd0633a7395d9e8cd2be4"
_COMPARISON_SHA = "f93910031088ea6000e31423f3e3510de9eb2b031fb73bc6c7e65aa9aa3eb404"
_LIGAND = {
    "ccd": "BTS",
    "author_chain": "B",
    "author_number": 401,
    "insertion_code": None,
}


def _pinned(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"changed input: {path.name}")
    return json.loads(data)


def _ca_groups(fields, keys):
    """Index the pinned, insertion-free protein chains by author label."""
    groups = {}
    positions = set()
    for i, key in enumerate(keys):
        if fields["group_type"][i] == "amino acid" and fields["atom_name"][i] == "CA":
            if key[:2] in positions:
                raise ValueError(f"ambiguous C-alpha for {key}")
            positions.add(key[:2])
            groups[key] = int(fields["group_index"][i])
    return groups


def _correspondence(bound, apo, case):
    checks = {}
    for label, chain_map in case["chain_maps"].items():
        chains = {}
        for source, target in chain_map.items():
            original = {(n, r) for c, n, r in bound if c == source}
            prepared = {(n, r) for c, n, r in apo if c == target}
            if not prepared or not prepared <= original:
                raise ValueError(
                    f"unverified chain correspondence {source} to {target}"
                )
            chains[source] = {
                "target": target,
                "bound_ca": len(original),
                "mapped_ca": len(prepared),
                "unmapped": sorted(original - prepared),
            }
        checks[label] = chains
    return checks


def _rebuild(case, protocol, structures):
    # Keep the optional provider stack out of the portable replay.
    import evaluate_design_panel as panel

    def read(role):
        return panel._atom_labels(panel._load_structure(structures, case[role]))

    fields, keys = read("bound")
    if {key for key in keys if key[2] == "BTS"} != {("B", "401", "BTS")}:
        raise ValueError("expected a single BTS instance at B401")
    bound = _ca_groups(fields, keys)
    apo = _ca_groups(*read("apo"))
    correspondence = _correspondence(bound, apo, case)
    targets = {
        (chain_map[c], n, r)
        for chain_map in case["chain_maps"].values()
        for c, n, r in case["reference_groups"]
    }
    row, _ = panel._run_case(case, protocol, structures)
    if row["unavailable_configurations"] or row["functional_groups_without_ca"]:
        raise ValueError("incomplete 1TCD panel analysis")
    analysis = row["analysis"]
    receptor = analysis["receptor"].copy()
    groups = receptor.pop("atom_groups")
    counts = Counter(groups)
    if list(groups) != sorted(groups) or sorted(counts) != list(range(len(counts))):
        raise ValueError("expected consecutive 1TCD atom groups")
    return {
        "receptor": receptor,
        "atom_counts_by_group": list(counts.values()),
        "correspondence": correspondence,
        "target_groups": [(*key, apo.get(key)) for key in sorted(targets)],
        **{
            field: analysis[field]
            for field in ("functional_atoms", "control_regions", "candidates", "ranks")
        },
    }


def _recorded_analysis(data):
    """Restore the axes and ranks used by recovery, omitting unused raw scores."""
    atom_groups = tuple(
        group
        for group, count in enumerate(data["atom_counts_by_group"])
        for _ in range(count)
    )
    return DesignAnalysis(
        ReceptorContext(**data["receptor"], atom_groups=atom_groups),
        tuple(data["functional_atoms"]),
        {name: tuple(atoms) for name, atoms in data["control_regions"].items()},
        tuple(
            DesignCandidate(
                site["site_id"], tuple(site["atoms"]), tuple(site["groups"])
            )
            for site in data["candidates"]
        ),
        scores={},
        ranks=data["ranks"],
        regional=None,
        selected=None,
        communication=None,
    )


def _definitions(case, comparison):
    # The original PDB contact set and a one-residue omission from issue #35.
    full = case["reference_groups"]
    reduced = [key for key in full if key != ["A", "75", "PHE"]]
    if comparison is not None:
        record = _pinned(comparison, _COMPARISON_SHA)
        if record["ligand"] != list(_LIGAND.values()):
            raise ValueError("different ligand instance in Sabueso comparison")
        for name, groups in (("road", full), ("q_biolip", reduced)):
            if record[name]["binding"] != [[c, int(n), None] for c, n, _ in groups]:
                raise ValueError(f"site differs from the Sabueso comparison for {name}")
    return {
        "ROAD 1SUX_B401BTS": (None, full),
        "Q-BioLiP BL554375": ("1sux_1", reduced),
    }


def _outcome(recovery):
    return {
        "eligible_mappings": recovery.eligible_mappings,
        "matched_sites": recovery.matched_sites,
        "rankings": [asdict(rank) for rank in recovery.rankings],
    }


def _evaluate(analysis, source, residues, chain_maps, targets, thresholds):
    """Keep each chain diagnostic within a single candidate and correspondence."""
    mappings = {}
    references = []
    for label, chain_map in chain_maps.items():
        by_chain = {}
        groups = []
        for chain, target in chain_map.items():
            positions = [
                (n, r, targets.get((target, n, r)))
                for c, n, r in residues
                if c == chain
            ]
            if not positions:
                raise ValueError(f"missing reference definition for chain {chain}")
            mapped = [g for _, _, g in positions if g is not None]
            groups.extend(mapped)
            by_chain[chain] = {
                "target": target,
                "mapped_groups": mapped,
                "unmapped": [(n, r) for n, r, g in positions if g is None],
                "coverage": len(mapped) / len(positions),
            }
        reference = ReferenceMapping(
            label, source, len(residues), tuple(sorted(groups))
        )
        references.append(reference)
        single = evaluate_site_recovery(analysis, [reference], **thresholds)
        both_evaluable = bool(single.eligible_mappings) and all(
            chain["mapped_groups"] for chain in by_chain.values()
        )
        hits = []
        for overlap in single.overlaps:
            if not overlap.overlap_groups:
                continue
            shared = {
                chain: sorted(
                    set(row["mapped_groups"]).intersection(overlap.overlap_groups)
                )
                for chain, row in by_chain.items()
            }
            hits.append(
                {
                    **asdict(overlap),
                    "by_source_chain": shared,
                    "both_chains": all(shared.values()) if both_evaluable else None,
                }
            )
        mappings[label] = {
            **_outcome(single),
            "coverage": reference.coverage,
            "by_source_chain": by_chain,
            "both_chain_sites": (
                [hit["site_id"] for hit in hits if hit["both_chains"]]
                if both_evaluable
                else None
            ),
            "positive_overlaps": hits,
        }
    pooled = evaluate_site_recovery(analysis, references, **thresholds)
    return {
        "residues": residues,
        "mappings": mappings,
        "equivalent_mappings": _outcome(pooled),
    }


def run(*, structures=None, comparison=None):
    """Replay the recorded cohort, optionally verifying either local input source."""
    panel = _pinned(_DATA / "design_panel.json", _PANEL_SHA)
    (case,) = (row for row in panel["cases"] if row["id"] == "tctim")
    protocol = panel["protocol"]
    data = _pinned(_DATA / "site_recovery_candidates.json", _CANDIDATES_SHA)
    if structures is not None:
        rebuilt = _rebuild(case, protocol, structures)
        if json.loads(json.dumps(rebuilt, allow_nan=False)) != data:
            raise ValueError("1TCD correspondence, candidates or ranks changed")
    analysis = _recorded_analysis(data)
    targets = {(c, n, r): group for c, n, r, group in data["target_groups"]}
    thresholds = {
        k: protocol[k] for k in ("top_k", "min_reference_coverage", "min_jaccard")
    }
    functional = {analysis.receptor.atom_groups[i] for i in analysis.functional_atoms}
    return {
        "panel_sha256": _PANEL_SHA,
        "candidates_sha256": _CANDIDATES_SHA,
        "sabueso_comparison_sha256": _COMPARISON_SHA,
        "pdb_assembly": case["assembly"],
        "ligand": _LIGAND,
        "bound": case["bound"],
        "apo": case["apo"],
        "correspondence": data["correspondence"],
        "target_groups": data["target_groups"],
        "thresholds": thresholds,
        "candidates": {
            site.site_id: {
                "size": len(site.groups),
                "functional_overlap": sorted(functional.intersection(site.groups)),
                "ranks": {
                    m: ranks[site.site_id] for m, ranks in analysis.ranks.items()
                },
            }
            for site in analysis.candidates
        },
        "references": {
            source: {
                "provider_assembly": assembly,
                **_evaluate(
                    analysis, source, groups, case["chain_maps"], targets, thresholds
                ),
            }
            for source, (assembly, groups) in _definitions(case, comparison).items()
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures", type=Path, help="Verify from 1TCD.pdb and 1SUX.pdb"
    )
    parser.add_argument(
        "--comparison", type=Path, help="Verify the Sabueso comparison JSON"
    )
    args = parser.parse_args()
    result = run(structures=args.structures, comparison=args.comparison)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
