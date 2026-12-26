"""Vary the bound ligand contact distance on fixed interface pockets."""

import argparse
import json
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

import replay_interface_site_recovery as interface
import replay_site_recovery_references as bts
import replay_subunit_recall as recall

from allomt import summarize_recovery_panel

_DATA = interface._DATA
_PROTOCOL_SHA = "b80393500e68f53a6ec2de4aa317e544dcb5ed388121d1b3a87d2c9266423cd9"
_CONTACTS_SHA = "676d5dd864bfbe7bc74e97f5fd3ff7e0e91244e1eee629e4ff5e89cc7fc9872f"


def _inputs(protocol):
    """Use exactly the original receptors, chain maps, candidates and ranks."""
    inputs = {
        name: bts._pinned(_DATA / name, digest)
        for name, digest in protocol["inputs"].items()
    }
    cases = {}
    for study in ("subunit_recall", "interface_site"):
        cohorts = inputs[f"{study}_candidates.json"]
        for case in inputs[f"{study}_protocol.json"]["cases"]:
            name = case["id"]
            cases[name] = (case, cohorts[name])
    (tim,) = (c for c in inputs["design_panel.json"]["cases"] if c["id"] == "tctim")
    cases["tctim"] = (tim | protocol["tctim"], inputs["site_recovery_candidates.json"])
    return cases


def _read_pair(case, data, structures):
    """Check the frozen receptor axis and the bound-to-receptor correspondence."""
    _, fields, _, target = interface._read_structure(structures, case["apo"])
    receptor = bts._recorded_analysis(data).receptor
    if (
        receptor.source_id != case["apo"]["sha256"]
        or tuple(fields["group_index"]) != receptor.atom_groups
    ):
        raise ValueError(f"receptor axis changed for {case['id']}")
    bound, bf, bk, source = interface._read_structure(structures, case["bound"])
    correspondence = (
        bts._correspondence if case["id"] == "tctim" else interface._correspondence
    )
    observed = correspondence(source, target, case)
    if json.loads(json.dumps(observed)) != data["correspondence"]:
        raise ValueError(f"correspondence changed for {case['id']}")
    if any(target.get((c, n, r)) != group for c, n, r, group in data["target_groups"]):
        raise ValueError(f"receptor positions changed for {case['id']}")
    return target, bound, bf, bk, source


def _measure(case, data, protocol, structures):
    """Read the pair once and retain only the differences from the 4 Å input."""
    import evaluate_design_panel as panel

    target, bound, bf, bk, source = _read_pair(case, data, structures)
    distances = protocol["contact_distances"]
    if distances["unit"] != "angstrom":
        raise ValueError("contact distances must be in angstroms")
    chains = tuple(next(iter(case["chain_maps"].values())))
    inner, anchor, outer = (
        panel._reference_groups(
            bound,
            bf,
            bk,
            case["ligand"],
            chains,
            distance,
            case["ligand_chain"],
            (case["ligand_number"],),
        )
        for distance in distances["values"]
    )
    if anchor != set(map(tuple, case["reference_groups"])) or not (
        inner <= anchor <= outer <= source.keys()
    ):
        raise ValueError(f"unexpected contact sets for {case['id']}")

    original = {(c, n, r) for c, n, r, _ in data["target_groups"]}
    positions = {
        (mapping[c], interface._target_number(case, c, n), r)
        for mapping in case["chain_maps"].values()
        for c, n, r in outer
    }
    return {
        "removed": sorted(anchor - inner),
        "added": sorted(outer - anchor),
        "new_targets": [(*k, target.get(k)) for k in sorted(positions - original)],
    }


def _references(case, delta):
    """Preserve the exact order of the original contact lists at the anchor."""
    anchor = case["reference_groups"]
    inner = [g for g in anchor if g not in delta["removed"]]
    outer = anchor + delta["added"]
    return inner, anchor, outer


def _score(case, data, residues, protocol, source, *, expected_subunits=None):
    expected = (
        {c for c, _, _ in case["reference_groups"]}
        if expected_subunits is None
        else set(expected_subunits)
    )
    observed = {c for c, _, _ in residues}
    missing = sorted(expected - observed)
    # With a missing side no correspondence represents the original interface.
    # An empty mapping set gives reference_unresolved without invented groups.
    definition = case | {"chain_maps": {}} if missing else case
    report, results = recall._compare(definition, data, source, residues, protocol)
    return {
        "reference_groups": residues,
        "missing_subunits": missing,
        "additional_subunits": sorted(observed - expected),
        **report,
    }, results


def _paired(anchor, current):
    """Report changes only for a pair of resolved interface references."""
    if not anchor["eligible_mappings"] or not current["eligible_mappings"]:
        return None
    return [
        {
            "min_subunit_recall": original["min_subunit_recall"],
            "pockets_changed": set(row["matched_sites"])
            != set(original["matched_sites"]),
            "winning_pairs_changed": set(row["winning_pairs"])
            != set(original["winning_pairs"]),
            "rank_changed": row["best_rank"] != original["best_rank"],
            "outcome_changed": row["outcome"] != original["outcome"],
        }
        for original, row in zip(anchor["rules"], current["rules"], strict=True)
    ]


def _added_hits(previous, current):
    """Identify the added ligand contacts hit by each pocket under each map."""
    added = [
        g for g in current["reference_groups"] if g not in previous["reference_groups"]
    ]
    positions = {}
    for label, parts in current["required_subunits"].items():
        positions[label] = {
            group: residue
            for chain, indices in parts.items()
            for group, residue in zip(
                indices,
                (g for g in current["reference_groups"] if g[0] == chain),
                strict=True,
            )
            if group is not None and residue in added
        }
    for row in current["positive_overlaps"]:
        lookup = positions[row["mapping"]]
        hits = [lookup[g] for g in row["overlap_groups"] if g in lookup]
        if hits:
            yield {"mapping": row["mapping"], "site_id": row["site_id"], "groups": hits}


def _anchor_report(protocol):
    original = recall.run()
    encoded = json.dumps(original, indent=2, allow_nan=False) + "\n"
    if sha256(encoded.encode()).hexdigest() != protocol["anchor_report_sha256"]:
        raise ValueError("the original 4 Å report changed")
    return original["cases"] | original["controls"]


def _compare(case, data, delta, protocol, original):
    data = data | {"target_groups": data["target_groups"] + delta["new_targets"]}
    distances = protocol["contact_distances"]["values"]
    anchor = protocol["anchor_index"]
    reports, results = [], []
    for i, residues in enumerate(_references(case, delta)):
        source = case["bound"]["pdb"]
        if i == anchor:
            source = case.get("anchor_control", source)
        row, scores = _score(case, data, residues, protocol, source)
        if i == anchor and any(
            row[k] != v for k, v in original.items() if k != "family"
        ):
            raise ValueError(f"4 Å comparison changed for {case['id']}")
        reports.append({"distance": distances[i], **row})
        results.append(scores)
    for i, row in enumerate(reports):
        if i != anchor:
            row["versus_anchor"] = _paired(reports[anchor], row)
        if i:
            row["hits_on_added_contacts"] = list(_added_hits(reports[i - 1], row))
    return {
        "family": case["family"],
        "contacts_removed": delta["removed"],
        "contacts_added": delta["added"],
        "distances": reports,
    }, results


def run(*, structures=None):
    """Compare the three contact distances, optionally verifying the inputs."""
    protocol = bts._pinned(_DATA / "interface_distance_protocol.json", _PROTOCOL_SHA)
    contacts = bts._pinned(_DATA / "interface_distance_contacts.json", _CONTACTS_SHA)
    baseline = _anchor_report(protocol)
    reports, primary = {}, {}
    for name, (case, data) in _inputs(protocol).items():
        if structures is not None:
            rebuilt = _measure(case, data, protocol, structures)
            if json.loads(json.dumps(rebuilt, allow_nan=False)) != contacts[name]:
                raise ValueError(f"contact changes differ for {name}")
        original = baseline[case.get("anchor_control", name)]
        reports[name], results = _compare(
            case, data, contacts[name], protocol, original
        )
        if name in protocol["primary_cases"]:
            primary[name] = results

    return {
        "protocol_sha256": _PROTOCOL_SHA,
        "contacts_sha256": _CONTACTS_SHA,
        "anchor_report_sha256": protocol["anchor_report_sha256"],
        "distance_unit": protocol["contact_distances"]["unit"],
        "thresholds": protocol["thresholds"],
        "cases": {name: reports[name] for name in protocol["primary_cases"]},
        "controls": {name: reports[name] for name in protocol["controls"]},
        "primary_only": [
            {
                "distance": distance,
                "min_subunit_recall": floor,
                "summary": asdict(
                    summarize_recovery_panel(
                        {name: scores[i][j] for name, scores in primary.items()},
                        methods=("geometry",),
                        baseline="geometry",
                        top_k=protocol["thresholds"]["top_k"],
                    )
                ),
            }
            for i, distance in enumerate(protocol["contact_distances"]["values"])
            for j, floor in enumerate(protocol["min_subunit_recall"])
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures", type=Path, help="Verify all eight structure pairs"
    )
    args = parser.parse_args()
    result = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
