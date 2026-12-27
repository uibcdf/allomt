"""Vary one 3TCT protein residue at a time on the frozen tafamidis panel."""

import argparse
import json
from collections import defaultdict
from hashlib import sha256
from math import isfinite
from pathlib import Path

import replay_interface_distance as distance
import replay_tafamidis_poses as poses

_DATA = poses._DATA
_PROTOCOL_SHA = "e25510f0d3d730748e095f058254723a61732efb99abda430f1878d10d93f82f"
_DISTANCES_SHA = "d7cf1db8738884a565f032995d59628d90244c5f01e8809814eec310474d61f7"


def _inputs(protocol):
    previous = distance.bts._pinned(
        _DATA / "tafamidis_poses_protocol.json", protocol["pose_protocol_sha256"]
    )
    if any(
        previous[key] != protocol[key]
        for key in ("contact_distances", "min_subunit_recall", "switch")
    ):
        raise ValueError("expected the #40 criteria")
    case, data, settings = poses._inputs(previous)
    frozen = distance.bts._pinned(
        _DATA / "tafamidis_poses_contacts.json", poses._CONTACTS_SHA
    )
    data = data | {"target_groups": data["target_groups"] + frozen["new_targets"]}
    return previous, case, data, settings


def _primary_label(site, atom_id):
    return str(site["location_id"][list(site["atom_id"]).index(str(atom_id))])


def _label_atoms(variable, alternate, atom_ids):
    """Return the observed primary and the atom names absent at each label."""
    primary = {_primary_label(alternate[i], atom_ids[i]) for i in variable.values()}
    if len(primary) != 1:
        raise ValueError("inconsistent primary residue labels")
    locations = {
        name: set(map(str, alternate[i]["location_id"])) for name, i in variable.items()
    }
    missing = {
        label: sorted(
            name for name, choices in locations.items() if label not in choices
        )
        for label in sorted(set.union(*locations.values()))
    }
    return primary.pop(), missing


def _ligands(previous, fields, keys, alternate, atom_ids):
    """Each position occurs once among the primary chains including assembly copies."""
    owners = {
        tuple(k): pose
        for pose, pair in previous["records_by_position"].items()
        for k in pair
    }
    indices = defaultdict(list)
    for i, (chain, n, name) in enumerate(keys):
        if (name, n) != (previous["ligand"], previous["ligand_number"]):
            continue
        label = _primary_label(alternate[i], atom_ids[i])
        indices[owners[chain, label]].append(i)
    if set(indices) != set(previous["records_by_position"]):
        raise ValueError("missing primary ligand position")
    for atoms in indices.values():
        if sorted(str(fields["atom_name"][i]) for i in atoms) != sorted(
            previous["heavy_atoms"]
        ):
            raise ValueError("expected one complete ligand per position")
    return indices


def _minima(panel, system, ligands, selected, keys, cutoffs):
    """Keep the four ligand blocks separate in one heavy-atom distance query."""
    ligand_atoms = [i for block in ligands.values() for i in block]
    matrix = panel.msm.structure.get_distances(
        system,
        selection=ligand_atoms,
        selection_2=selected,
        structure_indices=0,
        pbc=False,
    )
    values = panel.puw.get_value(matrix, to_unit="angstrom")[0]
    result = {}
    start = 0
    for pose, block in ligands.items():
        minima = {}
        stop = start + len(block)
        for i, value in zip(selected, values[start:stop].min(axis=0), strict=True):
            group = keys[i]
            minima[group] = min(float(value), minima.get(group, float("inf")))
        start = stop
        for group, value in minima.items():
            rounded = round(value, 6)
            if not isfinite(value) or any(
                (value <= d) != (rounded <= d) for d in cutoffs
            ):
                raise ValueError("distance cannot be recorded at six decimals")
            minima[group] = rounded
        result[pose] = minima
    return result


def _measure(case, data, protocol, previous, anchor, structures):
    """Resolve both assembly copies together and restore them after each observation."""
    import evaluate_design_panel as panel

    msm, puw = panel.msm, panel.puw
    target, system, fields, keys, _ = distance._read_pair(case, data, structures)
    distances = protocol["contact_distances"]
    if (
        distances["unit"] != "angstrom"
        or previous["coordinate_tolerance"]["unit"] != "angstrom"
    ):
        raise ValueError("expected angstroms")
    cutoffs = distances["values"]
    tolerance = previous["coordinate_tolerance"]["value"]
    (alternate,) = msm.get(system, structure_indices=0, alternate_location=True)
    atom_ids = msm.get(system, element="atom", atom_id=True)

    def coordinates():
        xyz = msm.get(system, element="atom", structure_indices=0, coordinates=True)
        return puw.get_value(xyz, to_unit="angstrom")[0]

    fixed = coordinates().copy()
    ligands = _ligands(previous, fields, keys, alternate, atom_ids)
    heavy = defaultdict(dict)
    for i, key in enumerate(keys):
        if fields["group_type"][i] == "amino acid" and fields["atom_type"][i] != "H":
            heavy[key][str(fields["atom_name"][i])] = i
    protein = sorted(i for atoms in heavy.values() for i in atoms.values())
    baseline = _minima(panel, system, ligands, protein, keys, cutoffs)
    for pose, rows in anchor.items():
        for row in rows:
            observed = {k for k, d in baseline[pose].items() if d <= row["distance"]}
            if observed != set(map(tuple, row["reference_groups"])):
                raise ValueError(f"primary contacts changed for {pose}")

    def check_coordinates(indices, label, variable):
        current = coordinates()
        expected = fixed.copy()
        for i in indices:
            site = alternate[i]
            values = puw.get_value(site["coordinates"], to_unit="angstrom")
            expected[i] = values[list(site["location_id"]).index(label)]
        if not (abs(current - expected) <= tolerance).all():
            raise ValueError(f"unexpected coordinate change at location {label}")
        signs = previous["assembly_operation"]["axis_signs"]
        for name, i in variable[0].items():
            j = variable[1][name]
            if (
                i in indices
                and not (abs(current[i] * signs - current[j]) <= tolerance).all()
            ):
                raise ValueError(f"broken assembly symmetry at location {label}")

    changes = []
    exchange = case["chain_maps"][protocol["exchange"]]
    projected = set()
    for key, atoms in heavy.items():
        chain, n, residue = key
        if chain not in protocol["protein_chains"] or not any(
            i in alternate for i in atoms.values()
        ):
            continue
        pair = (key, (exchange[chain], n, residue))
        variable = [{a: i for a, i in heavy[g].items() if i in alternate} for g in pair]
        primary, missing = _label_atoms(variable[0], alternate, atom_ids)
        if variable[0].keys() != variable[1].keys() or _label_atoms(
            variable[1], alternate, atom_ids
        ) != (primary, missing):
            raise ValueError(f"assembly copies disagree for {key}")
        observations = {}
        for label, absent in missing.items():
            indices = sorted(
                i for v in variable for a, i in v.items() if a not in absent
            )
            selected = sorted(
                i for g in pair for a, i in heavy[g].items() if a not in absent
            )
            if label != primary:
                msm.build.solve_atoms_with_alternate_location(
                    system, selection=indices, structure_indices=0, location_id=label
                )
            check_coordinates(indices, label, variable)
            values = (
                baseline
                if label == primary
                else _minima(panel, system, ligands, selected, keys, cutoffs)
            )
            observations[label] = {
                "absent": absent,
                "by_pose": {
                    pose: [by_group[g] for g in pair]
                    for pose, by_group in values.items()
                },
            }
            if not absent:
                projected.update(
                    (mapping[c], n, residue)
                    for c, _, _ in pair
                    if any(
                        by_group[c, n, residue] <= max(cutoffs)
                        for by_group in values.values()
                    )
                    for mapping in case["chain_maps"].values()
                )
            if label != primary:
                msm.build.solve_atoms_with_alternate_location(
                    system, selection=indices, structure_indices=0, location_id=primary
                )
                if not (coordinates() == fixed).all():
                    raise ValueError("failed to restore primary coordinates")
        changes.append(
            {
                "residue": key,
                "copy": pair[1][0],
                "primary": primary,
                "atoms": sorted(variable[0]),
                "locations": observations,
            }
        )
    original = {(c, n, r) for c, n, r, _ in data["target_groups"]}
    return {
        "unit": "angstrom",
        "residues": changes,
        "new_targets": [
            (*key, target.get(key)) for key in sorted(projected - original)
        ],
    }


def _inventory(snapshot, protocol):
    if (
        snapshot["unit"] != "angstrom"
        or protocol["contact_distances"]["unit"] != "angstrom"
    ):
        raise ValueError("expected distances in angstroms")
    complete, partial = [], []
    residues = snapshot["residues"]
    for site in residues:
        for label, record in site["locations"].items():
            if record["absent"]:
                partial.append(
                    {
                        "residue": site["residue"],
                        "location": label,
                        "absent": record["absent"],
                    }
                )
            elif label != site["primary"]:
                complete.append((site, label))
    if (
        len({tuple(s["residue"]) for s in residues})
        != protocol["residues_before_symmetry"]
        or 2 * sum(len(s["atoms"]) for s in residues)
        != protocol["variable_atoms_in_assembly"]
        or len(complete) != protocol["complete_changes"]
        or partial != protocol["partial_labels"]
    ):
        raise ValueError("protein alternate inventory changed")
    return complete, partial


def _reference(site, label, pose, original):
    """Replace just the two copies of a residue in the original contact set."""
    chain, n, name = site["residue"]
    pair = [(chain, n, name), (site["copy"], n, name)]
    baseline = set(map(tuple, original["reference_groups"]))

    def contacts(location):
        record = site["locations"][location]
        if record["absent"]:
            raise ValueError("cannot score an incomplete alternate")
        return {
            group
            for group, value in zip(pair, record["by_pose"][pose], strict=True)
            if value <= original["distance"]
        }

    if contacts(site["primary"]) != baseline.intersection(pair):
        raise ValueError("primary residue contacts changed")
    return baseline.difference(pair) | contacts(label)


def _compare(site, label, anchor, case, data, previous, settings):
    """Only a changed contact set can change recovery on these frozen pockets."""
    changes, positions = [], {}
    for pose, rows in anchor.items():
        ligand_chain, _ = previous["records_by_position"][pose][0]
        positions[pose] = []
        for original in rows:
            baseline = set(map(tuple, original["reference_groups"]))
            reference = _reference(site, label, pose, original)
            if reference == baseline:
                positions[pose].append(original)
                continue
            row, _ = distance._score(
                case,
                data,
                sorted(reference),
                settings,
                case["bound"]["pdb"],
                expected_subunits=previous["source_subunits"][ligand_chain],
            )
            poses._missed_groups(row)
            positions[pose].append(row)
            comparison = distance._paired(original, row)
            if comparison is not None:
                for diff, before, after in zip(
                    comparison, original["rules"], row["rules"], strict=True
                ):
                    diff["qualifying_count_change"] = (
                        after["qualifying_pockets"] - before["qualifying_pockets"]
                    )
                    diff["top_k_changed"] = (before["outcome"] == "recovered") != (
                        after["outcome"] == "recovered"
                    )
            changes.append(
                {
                    "pose": pose,
                    "distance": original["distance"],
                    "added": sorted(reference - baseline),
                    "removed": sorted(baseline - reference),
                    "versus_primary": comparison,
                    "result": row,
                }
            )
    return {
        "residue": site["residue"],
        "copy": site["copy"],
        "primary": site["primary"],
        "location": label,
        "changes": changes,
        "by_distance": [
            poses._switch(positions, i, previous)
            for i in range(len(previous["contact_distances"]["values"]))
        ],
    }


def _summary(alternatives, protocol):
    """Count comparisons within one family, including alternatives with no changes."""
    for i, cutoff in enumerate(protocol["contact_distances"]["values"]):
        changes = [
            change
            for trial in alternatives
            for change in trial["changes"]
            if change["distance"] == cutoff
        ]
        paired = [
            c["versus_primary"] for c in changes if c["versus_primary"] is not None
        ]
        yield {
            "distance": cutoff,
            "contact_changes": len(changes),
            "unresolved": sum(
                len(trial["by_distance"][i]["unresolved"]) for trial in alternatives
            ),
            "switch_across_all_positions": sum(
                trial["by_distance"][i]["persists"] for trial in alternatives
            ),
            "rules": [
                {
                    "min_subunit_recall": floor,
                    "winner_changes": sum(
                        pair[j]["pockets_changed"] for pair in paired
                    ),
                    "top_k_changes": sum(pair[j]["top_k_changed"] for pair in paired),
                }
                for j, floor in enumerate(protocol["min_subunit_recall"])
            ],
        }


def run(*, structures=None):
    """Check #40, then score all complete substitutions against their own controls."""
    protocol = distance.bts._pinned(
        _DATA / "ttr_protein_alternates_protocol.json", _PROTOCOL_SHA
    )
    snapshot = distance.bts._pinned(
        _DATA / "ttr_protein_alternates_distances.json", _DISTANCES_SHA
    )
    previous, case, data, settings = _inputs(protocol)
    baseline = poses.run(structures=structures)
    encoded = json.dumps(baseline, indent=2, allow_nan=False) + "\n"
    if sha256(encoded.encode()).hexdigest() != protocol["pose_report_sha256"]:
        raise ValueError("the original tafamidis report changed")
    anchor = baseline["positions"]
    if structures is not None:
        rebuilt = _measure(case, data, protocol, previous, anchor, structures)
        if json.loads(json.dumps(rebuilt, allow_nan=False)) != snapshot:
            raise ValueError("protein alternate distances or positions changed")
    complete, partial = _inventory(snapshot, protocol)
    data = data | {"target_groups": data["target_groups"] + snapshot["new_targets"]}
    alternatives = [
        _compare(site, label, anchor, case, data, previous, settings)
        for site, label in complete
    ]
    return {
        "protocol_sha256": _PROTOCOL_SHA,
        "distances_sha256": _DISTANCES_SHA,
        "pose_report_sha256": protocol["pose_report_sha256"],
        "family": case["family"],
        "candidate_count": len(data["candidates"]),
        "comparison_count_per_distance": len(complete) * len(anchor),
        "summary": list(_summary(alternatives, protocol)),
        "distance_unit": snapshot["unit"],
        "switch": protocol["switch"],
        "primary": anchor,
        "excluded_partial_labels": partial,
        "alternatives": alternatives,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures", type=Path, help="Verify the 1F41 and 3TCT files"
    )
    args = parser.parse_args()
    result = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
