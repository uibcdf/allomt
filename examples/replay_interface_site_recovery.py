"""Compare whole-site and per-subunit recovery on frozen dimer candidates."""

import argparse
import json
from collections import Counter
from dataclasses import asdict
from math import isfinite
from pathlib import Path

import replay_site_recovery_references as bts

from allomt import ReferenceMapping, evaluate_site_recovery, summarize_recovery_panel

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PROTOCOL_SHA = "d67de6a1cea3794b2c6bf5c5df867a21b8b28e54327c611c786fb414a9cca95a"
_CANDIDATES_SHA = "985e05dfa00e0ff03b5954c20c9a3423af2cbaa55775e9d3cff6141c460f60fe"


def _read_structure(directory, record):
    import evaluate_design_panel as panel

    system = panel._load_structure(directory, record)
    fields, keys = panel._atom_labels(system)
    return system, fields, keys, bts._ca_groups(fields, keys)


def _target_number(case, source, number):
    """Apply a declared author-number offset before looking up receptor groups."""
    offset = case.get("number_offsets", {}).get(source, 0)
    return str(int(number) + offset) if offset else number


def _correspondence(source_groups, target_groups, case):
    """Keep the denominators for each pair of chains under each correspondence."""
    result = {}
    for label, mapping in case["chain_maps"].items():
        chains = {}
        for source, target in mapping.items():
            bound = {(n, r) for c, n, r in source_groups if c == source}
            receptor = {(n, r) for c, n, r in target_groups if c == target}
            shared = {
                (n, r)
                for n, r in bound
                if (_target_number(case, source, n), r) in receptor
            }
            if not shared:
                raise ValueError(f"unverified correspondence from {source} to {target}")
            chains[source] = {
                "target": target,
                "bound_ca": len(bound),
                "receptor_ca": len(receptor),
                "mapped_ca": len(shared),
                "unmapped": sorted(bound - shared),
            }
        result[label] = chains
    return result


def _rebuild(case, protocol, directory):
    """Verify the reference and detect the complete cohort without the modulator."""
    import evaluate_design_panel as panel

    receptor, fields, keys, target = _read_structure(directory, case["apo"])
    bound, bf, bk, source = _read_structure(directory, case["bound"])
    threshold = protocol["contact_threshold"]
    if threshold["unit"] != "angstrom":
        raise ValueError("the panel contact protocol requires angstroms")
    first = next(iter(case["chain_maps"].values()))
    observed = panel._reference_groups(
        bound,
        bf,
        bk,
        case["ligand"],
        tuple(first),
        threshold["value"],
        case["ligand_chain"],
        (case["ligand_number"],),
    )
    if (
        observed != set(map(tuple, case["reference_groups"]))
        or not observed <= source.keys()
    ):
        raise ValueError(f"bound contacts changed for {case['id']}")
    correspondence = _correspondence(source, target, case)
    positions = {
        (mapping[c], _target_number(case, c, n), r)
        for mapping in case["chain_maps"].values()
        for c, n, r in observed
    }

    chains = tuple(first.values())
    query = " or ".join(f"chain_id == {json.dumps(c)}" for c in chains)
    pockets = panel.topomt.get_topography(
        receptor,
        selection=f'group_type == "amino acid" and ({query})',
        structure_index=protocol["structure_index"],
        method=protocol["detector"],
        implementation=protocol["implementation"],
    )
    axis = tuple(int(g) for g in fields["group_index"])
    counts = Counter(axis)
    if list(axis) != sorted(axis) or sorted(counts) != list(range(len(counts))):
        raise ValueError("expected consecutive original receptor groups")
    candidates = []
    scores = {}
    for label, pocket in pockets.items():
        atoms = sorted({int(i) for i in pocket.atom_indices})
        if not atoms or any(
            i < 0 or keys[i][0] not in chains or fields["group_type"][i] != "amino acid"
            for i in atoms
        ):
            raise ValueError("invalid pocket membership on the original receptor")
        scores[label] = float(pocket.score)
        if not isfinite(scores[label]):
            raise ValueError("expected finite geometry scores")
        candidates.append(
            {
                "site_id": label,
                "atoms": atoms,
                "groups": sorted({axis[i] for i in atoms}),
            }
        )
    # Competition ranks from full-precision scores, before any reference comparison.
    ranks = {
        label: 1 + sum(other > score for other in scores.values())
        for label, score in scores.items()
    }
    return {
        "receptor": {
            "source_id": case["apo"]["sha256"],
            "assembly": "+".join(chains),
            "structure_index": protocol["structure_index"],
        },
        "atom_counts_by_group": list(counts.values()),
        "correspondence": correspondence,
        "target_groups": [(*key, target.get(key)) for key in sorted(positions)],
        "functional_atoms": [],
        "control_regions": {},
        "candidates": candidates,
        "ranks": {"geometry": ranks},
    }


def _outcome(result):
    return {
        "eligible_mappings": result.eligible_mappings,
        "matched_sites": result.matched_sites,
        "rankings": [asdict(row) for row in result.rankings],
    }


def _reference_mappings(data, case, residues, source):
    """Keep only contacting subunits in each full assembly correspondence."""
    groups = {(c, n, r): group for c, n, r, group in data["target_groups"]}
    contacting = {c for c, _, _ in residues}
    references, parts = [], {}
    for label, mapping in case["chain_maps"].items():
        subunits = {
            chain: tuple(
                groups[target, _target_number(case, c, n), r]
                for c, n, r in residues
                if c == chain
            )
            for chain, target in mapping.items()
            if chain in contacting
        }
        parts[label] = subunits
        mapped = tuple(
            sorted(g for sub in subunits.values() for g in sub if g is not None)
        )
        references.append(ReferenceMapping(label, source, len(residues), mapped))
    return references, parts


def _compare(data, case, residues, source, thresholds):
    analysis = bts._recorded_analysis(data)
    references, parts = _reference_mappings(data, case, residues, source)
    whole = evaluate_site_recovery(analysis, references, **thresholds)
    interface = evaluate_site_recovery(
        analysis, references, required_subunits=parts, **thresholds
    )
    inspected = {(o.mapping, o.site_id): o for o in interface.overlaps}
    sizes = {site.site_id: len(site.groups) for site in analysis.candidates}
    hits = []
    for overlap in whole.overlaps:
        if not overlap.overlap_groups:
            continue
        checked = inspected.get((overlap.mapping, overlap.site_id))
        hits.append(
            {
                **asdict(overlap),
                "candidate_size": sizes[overlap.site_id],
                "mapped_recall_by_subunit": checked.mapped_recall_by_subunit
                if checked
                else None,
                "covers_all_subunits": checked.covers_all_subunits if checked else None,
                "ranks": {
                    name: ranks[overlap.site_id]
                    for name, ranks in analysis.ranks.items()
                },
            }
        )
    highest = max((row["mapped_reference_recall"] for row in hits), default=None)
    return (
        {
            "source": source,
            "residues": residues,
            "candidate_count": len(sizes),
            "correspondence": data["correspondence"],
            "required_subunits": interface.required_subunits,
            "coverage_by_subunit": interface.coverage_by_subunit,
            "whole_site": _outcome(whole),
            "every_subunit": _outcome(interface),
            "highest_recall": [
                (row["mapping"], row["site_id"])
                for row in hits
                if row["mapped_reference_recall"] == highest
            ],
            "positive_overlaps": hits,
        },
        whole,
        interface,
    )


def _cases(protocol, recorded, structures=None):
    for case in protocol["cases"]:
        name = case["id"]
        data = recorded[name]
        if structures is not None:
            rebuilt = _rebuild(case, protocol, structures)
            if json.loads(json.dumps(rebuilt, allow_nan=False)) != data:
                raise ValueError(f"correspondence, pockets or ranks changed for {name}")
        yield case, data


def _bts_controls():
    panel = bts._pinned(_DATA / "design_panel.json", bts._PANEL_SHA)
    (tim,) = (row for row in panel["cases"] if row["id"] == "tctim")
    data = bts._pinned(_DATA / "site_recovery_candidates.json", bts._CANDIDATES_SHA)
    for source, (_, residues) in bts._definitions(tim, None).items():
        yield tim, data, source, residues


def run(*, structures=None):
    """Replay two new cases and earlier controls, keeping the denominators separate."""
    protocol = bts._pinned(_DATA / "interface_site_protocol.json", _PROTOCOL_SHA)
    recorded = bts._pinned(_DATA / "interface_site_candidates.json", _CANDIDATES_SHA)
    thresholds = protocol["thresholds"]
    cases = {}
    new = {"whole_site": {}, "every_subunit": {}}
    for case, data in _cases(protocol, recorded, structures):
        name = case["id"]
        report, whole, interface = _compare(
            data, case, case["reference_groups"], case["bound"]["pdb"], thresholds
        )
        cases[name] = {"role": case["role"], "family": case["family"], **report}
        if case["role"].startswith("new_"):
            new["whole_site"][name] = whole
            new["every_subunit"][name] = interface

    controls = {}
    for tim, data, source, residues in _bts_controls():
        controls[source], _, _ = _compare(data, tim, residues, source, thresholds)

    return {
        "protocol_sha256": _PROTOCOL_SHA,
        "candidates_sha256": _CANDIDATES_SHA,
        "tctim_candidates_sha256": bts._CANDIDATES_SHA,
        "thresholds": thresholds,
        "cases": cases,
        "tctim_development": controls,
        "new_cases_only": {
            label: asdict(
                summarize_recovery_panel(
                    results,
                    methods=("geometry",),
                    baseline="geometry",
                    top_k=thresholds["top_k"],
                )
            )
            for label, results in new.items()
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures", type=Path, help="Verify the three assembly pairs"
    )
    args = parser.parse_args()
    result = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
