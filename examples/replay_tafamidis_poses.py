"""Compare the deposited 3TCT tafamidis positions on the same 1F41 pockets."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import replay_interface_distance as distance

_DATA = distance._DATA
_PROTOCOL_SHA = "f395a36bdf5f49b17377d8e0e69cbe5b4bcd645609ab281fcaf9413a7c62f68b"
_CONTACTS_SHA = "ffb25f419f38a8af5bc40b9f8339e741a6b3422747c49ad42f5a63263c219756"


def _inputs(protocol):
    previous = distance.bts._pinned(
        _DATA / "interface_distance_protocol.json", protocol["distance_protocol_sha256"]
    )
    if any(
        previous[k] != protocol[k] for k in ("contact_distances", "min_subunit_recall")
    ):
        raise ValueError("expected the original distances and recall criteria")
    case, data = distance._inputs(previous)[protocol["case"]]
    return case, data, previous


def _check_positions(records, protocol):
    """Check coincidence by atom name in the assembly frame and under operator 2."""
    tolerance = protocol["coordinate_tolerance"]
    if tolerance["unit"] != "angstrom":
        raise ValueError("coordinate tolerance must be in angstroms")
    names = set(protocol["heavy_atoms"])
    owners = {
        tuple(record): pose
        for pose, pair in protocol["records_by_position"].items()
        for record in pair
    }
    if records.keys() != owners.keys() or any(
        set(x) != names for x in records.values()
    ):
        raise ValueError("incomplete tafamidis records")
    partners = {
        x: y for a, b in protocol["symmetry_pairs"] for x, y in ((a, b), (b, a))
    }
    signs = protocol["assembly_operation"]["axis_signs"]
    for first, pose in owners.items():
        for second, other in owners.items():
            for factors, expected in (((1, 1, 1), pose), (signs, partners[pose])):
                same = all(
                    abs(a * factor - b) <= tolerance["value"]
                    for name in names
                    for a, b, factor in zip(
                        records[first][name],
                        records[second][name],
                        factors,
                        strict=True,
                    )
                )
                if same != (other == expected):
                    raise ValueError(
                        f"unexpected assembly relation for {first} and {second}"
                    )


def _measure(case, data, protocol, structures):
    """Resolve whole ligand records while keeping the original protein coordinates."""
    import evaluate_design_panel as panel

    msm, puw = panel.msm, panel.puw
    target, bound, fields, keys, source = distance._read_pair(case, data, structures)
    (alternate,) = msm.get(
        bound, element="atom", structure_indices=0, alternate_location=True
    )
    ligand, number = protocol["ligand"], protocol["ligand_number"]
    chains = tuple(next(iter(case["chain_maps"].values())))
    protein = [i for i, key in enumerate(keys) if key[0] in chains]
    distances = protocol["contact_distances"]
    if distances["unit"] != "angstrom":
        raise ValueError("contact distances must be in angstroms")

    def coordinates(indices):
        xyz = msm.get(
            bound,
            element="atom",
            selection=indices,
            structure_indices=0,
            coordinates=True,
        )
        return puw.get_value(xyz, to_unit="angstrom")[0]

    fixed = coordinates(protein).copy()
    atoms = {}
    for i, (chain, n, name) in enumerate(keys):
        if (name, n) == (ligand, number) and fields["atom_type"][i] != "H":
            atoms.setdefault(chain, []).append(i)
    records, contacts = {}, {}
    for chain, indices in atoms.items():
        names = [str(fields["atom_name"][i]) for i in indices]
        if sorted(names) != sorted(protocol["heavy_atoms"]):
            raise ValueError(f"unexpected 3MI atom names on {chain}")
        for i in indices:
            site = alternate[i]
            if sorted(site["location_id"]) != ["A", "B"] or any(
                value != protocol["occupancy"] for value in site["occupancy"]
            ):
                raise ValueError(f"unexpected alternate sites on {chain}")
        for label in ("A", "B"):
            msm.build.solve_atoms_with_alternate_location(
                bound, selection=indices, structure_indices=0, location_id=label
            )
            chosen = coordinates(indices).copy()
            for i, point in zip(indices, chosen, strict=True):
                site = alternate[i]
                values = puw.get_value(site["coordinates"], to_unit="angstrom")
                expected = values[list(site["location_id"]).index(label)]
                if not (
                    abs(point - expected) <= protocol["coordinate_tolerance"]["value"]
                ).all():
                    raise ValueError(f"wrong coordinates for {chain} alternate {label}")
            records[chain, label] = dict(zip(names, chosen, strict=True))
            if not (coordinates(protein) == fixed).all():
                raise ValueError("protein coordinates changed during ligand selection")
            sets = [
                panel._reference_groups(
                    bound, fields, keys, ligand, chains, cutoff, chain, (number,)
                )
                for cutoff in distances["values"]
            ]
            if not sets[0] <= sets[1] <= sets[2] <= source.keys():
                raise ValueError(
                    f"unexpected contact sets on {chain} alternate {label}"
                )
            contacts[chain, label] = sets

    _check_positions(records, protocol)
    positions = {}
    projected = set()
    for pose, pair in protocol["records_by_position"].items():
        first, second = map(tuple, pair)
        if contacts[first] != contacts[second]:
            raise ValueError(f"coincident records disagree for {pose}")
        inner, anchor, outer = contacts[first]
        positions[pose] = {
            "reference_groups": sorted(anchor, key=lambda g: (g[0], int(g[1]))),
            "removed": sorted(anchor - inner),
            "added": sorted(outer - anchor),
        }
        projected.update(
            (mapping[c], n, r)
            for mapping in case["chain_maps"].values()
            for c, n, r in outer
        )
    original = {(c, n, r) for c, n, r, _ in data["target_groups"]}
    return {
        "positions": positions,
        "new_targets": [
            (*key, target.get(key)) for key in sorted(projected - original)
        ],
    }


def _anchor(protocol):
    original = distance.run()
    encoded = json.dumps(original, indent=2, allow_nan=False) + "\n"
    if sha256(encoded.encode()).hexdigest() != protocol["distance_report_sha256"]:
        raise ValueError("the original distance report changed")
    return original["cases"][protocol["case"]]["distances"]


def _missed_groups(row):
    """Report the mapped residues missed by each pocket in source numbering."""
    for hit in row["positive_overlaps"]:
        parts = row["required_subunits"][hit["mapping"]]
        hit["missed_mapped_groups"] = [
            residue
            for chain, indices in parts.items()
            for group, residue in zip(
                indices,
                (g for g in row["reference_groups"] if g[0] == chain),
                strict=True,
            )
            if group is not None and group not in hit["overlap_groups"]
        ]


def _score(pose, contacts, case, data, protocol, previous, anchor):
    ligand_chain, _ = protocol["records_by_position"][pose][0]
    sides = protocol["source_subunits"][ligand_chain]
    definition = case | {"reference_groups": contacts["reference_groups"]}
    rows = []
    for reference, original in zip(
        distance._references(definition, contacts), anchor, strict=True
    ):
        row, _ = distance._score(
            definition,
            data,
            reference,
            previous,
            case["bound"]["pdb"],
            expected_subunits=sides,
        )
        if pose == protocol["anchor_pose"] and any(
            original[k] != v for k, v in row.items()
        ):
            raise ValueError("the original C_A result changed")
        _missed_groups(row)
        rows.append(
            {
                "distance": original["distance"],
                **row,
                "versus_anchor_pose": distance._paired(original, row),
            }
        )
    return rows


def _symmetry(first, second, exchange):
    """Check the exchanged references and the pocket decisions separately."""
    checks = []
    for a, b in zip(first, second, strict=True):
        paired = distance._paired(a, b)
        checks.append(
            {
                "distance": a["distance"],
                "same_contacts_after_exchange": {
                    (exchange[c], n, r) for c, n, r in a["reference_groups"]
                }
                == set(map(tuple, b["reference_groups"])),
                "same_decisions": None
                if paired is None
                else all(
                    not (
                        r["pockets_changed"]
                        or r["rank_changed"]
                        or r["outcome_changed"]
                    )
                    for r in paired
                ),
            }
        )
    return checks


def _switch(positions, index, protocol):
    rule = protocol["switch"]
    ranks, unresolved = {}, []
    for pose, rows in positions.items():
        row = rows[index]
        if not row["eligible_mappings"]:
            unresolved.append(pose)
        by_floor = {r["min_subunit_recall"]: r["best_rank"] for r in row["rules"]}
        ranks[pose] = [by_floor[rule["baseline"]], by_floor[rule["stricter"]]]
    return {
        "distance": protocol["contact_distances"]["values"][index],
        "best_ranks": ranks,
        "unresolved": unresolved,
        "persists": not unresolved
        and all(pair == rule["ranks"] for pair in ranks.values()),
    }


def run(*, structures=None):
    """Replay the four positions within one family and optionally verify all copies."""
    protocol = distance.bts._pinned(
        _DATA / "tafamidis_poses_protocol.json", _PROTOCOL_SHA
    )
    frozen = distance.bts._pinned(
        _DATA / "tafamidis_poses_contacts.json", _CONTACTS_SHA
    )
    case, data, previous = _inputs(protocol)
    if structures is not None:
        rebuilt = _measure(case, data, protocol, structures)
        if json.loads(json.dumps(rebuilt, allow_nan=False)) != frozen:
            raise ValueError("tafamidis contacts or receptor groups changed")
    data = data | {"target_groups": data["target_groups"] + frozen["new_targets"]}
    anchor = _anchor(protocol)
    positions = {
        pose: _score(
            pose, frozen["positions"][pose], case, data, protocol, previous, anchor
        )
        for pose in protocol["records_by_position"]
    }
    return {
        "protocol_sha256": _PROTOCOL_SHA,
        "contacts_sha256": _CONTACTS_SHA,
        "distance_report_sha256": protocol["distance_report_sha256"],
        "family": case["family"],
        "receptor": case["apo"]["pdb"],
        "candidate_count": len(data["candidates"]),
        "distance_unit": protocol["contact_distances"]["unit"],
        "thresholds": previous["thresholds"],
        "records_by_position": protocol["records_by_position"],
        "positions": positions,
        "symmetry_checks": [
            {
                "pair": [a, b],
                "checks": _symmetry(
                    positions[a], positions[b], case["chain_maps"]["exchange_copies"]
                ),
            }
            for a, b in protocol["symmetry_pairs"]
        ],
        "switch": protocol["switch"],
        "by_distance": [_switch(positions, i, protocol) for i in range(len(anchor))],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures", type=Path, help="Verify 3TCT and 1F41 assembly 1"
    )
    args = parser.parse_args()
    result = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
