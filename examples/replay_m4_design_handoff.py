"""Replay the deposited M4 site, LY2033298 pose and functional decision."""

import argparse
import json
from dataclasses import asdict
from functools import partial
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

import elastnetmt as enm
import molsysmt as msm
import numpy as np
import pyunitwizard as puw
from evaluate_design_panel import _atom_labels, _load_structure, _reference_groups
from pharmacophoremt.modeler import get_features
from pharmacophoremt.screening import PoseEvaluator
from replay_m4_functional import _alpha_carbons, _interface_groups
from replay_m4_functional_design import _PROTOCOL as _FUNCTIONAL_PROTOCOL
from replay_m4_functional_design import _comparison_inputs, _criterion_summary
from replay_tctim_handoff import _atom_keys, _export_hypotheses, _group_atom_keys
from replay_tctim_handoff import replay as replay_tctim

from allomt import (
    CandidatePose,
    ReceptorContext,
    assess_sites,
    capture_site_features,
    evaluate_site_poses,
    select_functional_candidates,
)

_PROTOCOL = _FUNCTIONAL_PROTOCOL.with_name("m4_design_handoff_protocol.json")


def _pinned_bytes(path, expected):
    content = path.read_bytes()
    if sha256(content).hexdigest() != expected:
        raise ValueError(f"{path} does not match the pinned SHA-256")
    return content


def _indices(keys):
    indices = {key: index for index, key in enumerate(keys)}
    if len(indices) != len(keys):
        raise ValueError("atom or group identities must be unique within each input")
    return indices


def _apply_template(system, template, source_keys, template_keys):
    source_index = _indices(source_keys)
    _indices(template_keys)
    if set(template_keys) != set(source_index):
        raise ValueError("chemical template and observed component need the same atoms")
    return msm.physchem.apply_chemical_template(
        system,
        template=template["template"],
        atom_correspondence=[
            (index, source_index[key]) for index, key in enumerate(template_keys)
        ],
        template_provenance=template["template_provenance"],
        connectivity_policy="complete_from_template",
    )["molecular_system"]


def _prepare_segment(segment, group_ids, disulfide, chemistry):
    repaired = msm.build.add_missing_heavy_atoms(segment, engine="PDBFixer")
    keys = _atom_keys(repaired)
    repaired = msm.build.add_missing_terminal_cappings(
        repaired,
        selection=[atom for atom, key in enumerate(keys) if key[1] == group_ids[-1]],
        keep_ids=True,
    )
    # The PDBFixer/OpenMM projection supplied connectivity and default false
    # aromatic flags. Leave those flags unknown for assignment from the template.
    flags, orders = msm.get(
        repaired, element="bond", bond_is_aromatic=True, bond_order=True
    )
    if any(flag for flag in flags) or any(order is not None for order in orders):
        raise ValueError("unexpected bond chemistry after heavy-atom reconstruction")
    msm.set(repaired, element="bond", bond_is_aromatic=[None] * len(flags))

    names = msm.get(repaired, element="group", group_name=True)
    if tuple(msm.get(repaired, element="group", group_id=True)) != group_ids:
        raise ValueError("reconstruction must preserve the observed residue segments")
    ss_pair = tuple(group_ids.index(residue) for residue in disulfide)
    if any(names[index] != "CYS" for index in ss_pair):
        raise ValueError("the deposited disulfide must map to the declared cysteines")
    states = [chemistry["histidine_state"] if name == "HIS" else name for name in names]
    for index in ss_pair:
        states[index] = "CYX"
    template = msm.physchem.get_peptide_chemical_template(
        states,
        n_terminal_state=chemistry["n_terminal_state"],
        c_terminal_state=chemistry["c_terminal_state"],
        disulfide_group_pairs=[ss_pair],
    )
    return _apply_template(
        repaired,
        template,
        _group_atom_keys(repaired),
        _group_atom_keys(template["template"]),
    )


def _coordinates(system):
    return puw.get_value(
        msm.get(system, element="atom", coordinates=True), to_unit="nm"
    )


def _prepare_receptor(system, deposited_atoms, protocol):
    raw = msm.extract(system, selection=deposited_atoms)
    keys = _atom_keys(raw)
    _indices(keys)
    group_ids = tuple(msm.get(raw, element="group", group_id=True))
    segments, assigned = [], []
    for segment in protocol["receptor_segments"]:
        first, last = (
            group_ids.index(segment[label])
            for label in ("first_group_id", "last_group_id")
        )
        groups = group_ids[first : last + 1]
        assigned.extend(groups)
        subset = msm.extract(
            raw, selection=[atom for atom, key in enumerate(keys) if key[1] in groups]
        )
        segments.append(
            _prepare_segment(
                subset, groups, segment["disulfide"], protocol["receptor_chemistry"]
            )
        )
    if tuple(assigned) != group_ids:
        raise ValueError(
            "the pinned segments must cover each observed residue exactly once"
        )
    prepared = msm.merge(segments)
    prepared_keys = _atom_keys(prepared)
    lookup = _indices(prepared_keys)
    mapped = [lookup[key] for key in keys]
    positions = _coordinates(prepared).copy()
    observed = _coordinates(raw)
    np.testing.assert_allclose(positions[:, mapped, :], observed, atol=1e-12, rtol=0)
    positions[:, mapped, :] = observed
    msm.set(prepared, element="atom", coordinates=puw.quantity(positions, "nm"))
    return prepared, dict(zip(deposited_atoms, mapped, strict=True))


def _prepare_ligand(system, deposited_atoms, template_bytes, component):
    ligand = msm.extract(system, selection=deposited_atoms)
    template = msm.physchem.get_chemical_template(component, source=template_bytes)
    names, elements = msm.get(ligand, element="atom", atom_name=True, atom_type=True)
    template_names, template_elements = msm.get(
        template["template"], element="atom", atom_name=True, atom_type=True
    )
    declared = dict(zip(template_names, template_elements, strict=True))
    if set(names) != declared.keys():
        raise ValueError(
            "the deposited ligand and CCD must contain the same named atoms"
        )
    # CCD uses canonical capitalization for the deposited CL element token.
    for atom, (name, element) in enumerate(zip(names, elements, strict=True)):
        expected = declared[name]
        if element != expected and element.casefold() == expected.casefold():
            msm.set(ligand, element="atom", selection=[atom], atom_type=[expected])
    prepared = _apply_template(ligand, template, names, template_names)
    return prepared, template["template_provenance"]


def _write_prepared(system, path):
    msm.convert(system, to_form="file:h5msm", output_filename=str(path))
    prepared = msm.convert(path, to_form="molsysmt.MolSys")
    if msm.get(prepared, connectivity_completeness=True) != "complete":
        raise ValueError(f"{path.name} must retain complete declared connectivity")
    if _atom_keys(prepared) != _atom_keys(system):
        raise ValueError(f"{path.name} did not preserve the prepared atom identities")
    return prepared, {
        "file": path.name,
        "sha256": sha256(path.read_bytes()).hexdigest(),
    }


def _functional_report(protocol, candidate_id, site_id):
    objective, profiles = _comparison_inputs(protocol)
    selection = select_functional_candidates(profiles, objective=objective)
    decision = next(
        row for row in selection.decisions if row.candidate_id == candidate_id
    )
    if decision.assay.site_id != site_id or decision.assay.intervention != candidate_id:
        raise ValueError(
            "functional evidence must refer to the evaluated candidate and site"
        )
    return {
        "candidate_id": decision.candidate_id,
        "assay": asdict(decision.assay),
        "objective": asdict(selection.objective),
        "uncertainty": protocol["uncertainty"],
        "source": protocol["source"],
        "family_candidates": list(profiles),
        "selected": selection.selected,
        "status": decision.status,
        "criteria": [_criterion_summary(row) for row in decision.criteria],
    }


def _structural_report(structures, output, protocol, functional):
    settings = functional["structures"]
    candidate_id = protocol["candidate_id"]
    candidate = functional["candidates"][candidate_id]
    site_id, ligand = candidate["site_id"], candidate["ligand"]
    template = protocol["ligand_template"]
    template_bytes = _pinned_bytes(structures / template["file"], template["sha256"])
    reference = _load_structure(structures, settings["reference"])
    bound = _load_structure(structures, candidate["member"])
    ref_fields, ref_labels = _atom_labels(reference)
    fields, labels = _atom_labels(bound)
    chain, cutoff = (
        settings["receptor_chain"],
        settings["heavy_contact_cutoff_angstrom"],
    )
    footprint = _reference_groups(
        bound,
        fields,
        labels,
        ligand["name"],
        (chain,),
        cutoff,
        ligand_chain=ligand["chain"],
        ligand_group_ids=(ligand["group_id"],),
    )
    interface = _interface_groups(
        reference, ref_fields, ref_labels, chain, settings["g_alpha_i1_chain"], cutoff
    )
    ref_ca = _alpha_carbons(ref_fields, ref_labels, chain)
    shared_ca = {
        label: atom
        for label, atom in _alpha_carbons(fields, labels, chain).items()
        if label in ref_ca
    }
    if not footprint or not interface or (footprint | interface) - shared_ca.keys():
        raise ValueError(
            "the ligand site and functional interface must map to observed Cα atoms"
        )
    deposited_atoms = [
        atom
        for atom, label in enumerate(labels)
        if label[0] == chain and fields["group_type"][atom] == "amino acid"
    ]
    ligand_atoms = [
        atom
        for atom, label in enumerate(labels)
        if label == (ligand["chain"], ligand["group_id"], ligand["name"])
    ]
    receptor, mapping = _prepare_receptor(bound, deposited_atoms, protocol)
    pose, ligand_provenance = _prepare_ligand(
        bound, ligand_atoms, template_bytes, ligand["name"]
    )
    receptor, receptor_artifact = _write_prepared(receptor, output / "7TRP-M4.h5msm")
    pose, pose_artifact = _write_prepared(pose, output / "7TRP-LY2033298.h5msm")
    deposited_coordinates = _coordinates(bound)
    np.testing.assert_array_equal(
        _coordinates(receptor)[:, list(mapping.values()), :],
        deposited_coordinates[:, deposited_atoms, :],
    )
    np.testing.assert_array_equal(
        _coordinates(pose), deposited_coordinates[:, ligand_atoms, :]
    )
    bound_keys, prepared_keys = _atom_keys(bound), _atom_keys(receptor)
    if _atom_keys(pose) != tuple(bound_keys[atom] for atom in ligand_atoms):
        raise ValueError(
            "the evaluated pose must retain the deposit's ligand atom identities"
        )

    context = ReceptorContext(
        receptor_artifact["sha256"],
        "7TRP observed M4, chain A",
        tuple(msm.get(receptor, element="atom", group_index=True)),
    )
    cutoff = f"{protocol['mechanical_cutoff_angstrom']} angstrom"
    nodes = [mapping[atom] for atom in shared_ca.values()]
    receiver_atoms = [
        mapping[atom] for key, atom in shared_ca.items() if key in interface
    ]
    model = enm.GaussianNetworkModel(
        receptor, selection=f"atom_index in {nodes}", cutoff=cutoff, pbc=False
    )
    positions = {int(atom): index for index, atom in enumerate(model.atom_indices)}
    if set(positions) != set(nodes):
        raise ValueError("the prepared GNM must retain the declared shared Cα atoms")
    response = model.perturbation_response(
        receivers=[positions[atom] for atom in receiver_atoms], n_modes="all"
    )
    site_map = {
        atom: mapping[atom] for atom in deposited_atoms if labels[atom] in footprint
    }
    assessment = assess_sites(
        response,
        receptor=context,
        sites={site_id: site_map.values()},
        functional_atoms=receiver_atoms,
        dci_baseline_sources=response.source_atoms,
    )
    features = capture_site_features(
        receptor,
        assessment,
        site_id=site_id,
        source_id=context.source_id,
        capture=get_features,
        families=protocol["feature_families"],
    )
    hypotheses, hypothesis_report = _export_hypotheses(
        features, output, "m4", profile=protocol["hypothesis_profile"]
    )
    pose_id = f"{candidate['member']['pdb']}:0:{ligand['chain']}:{ligand['group_id']}:{ligand['name']}"
    fits = evaluate_site_poses(
        hypotheses,
        [CandidatePose(candidate_id, pose_id, pose)],
        receptor_source_id=context.source_id,
        receptor_structure_index=context.structure_index,
        evaluator=partial(PoseEvaluator, **protocol["pose_evaluation"]),
    )
    observed_indices = set(mapping.values())
    return {
        "candidate_id": candidate_id,
        "site_id": site_id,
        "reference": settings["reference"],
        "bound": candidate["member"],
        "receptor": {
            **receptor_artifact,
            "frame": context.structure_index,
            "chemical_state": context.chemical_state,
            "assembly": context.assembly,
            "observed_atom_count": len(mapping),
            "generated_atoms": [
                key for i, key in enumerate(prepared_keys) if i not in observed_indices
            ],
        },
        "site_atoms": [
            {
                "deposited_index": atom,
                "prepared_index": prepared,
                "identity": bound_keys[atom],
            }
            for atom, prepared in site_map.items()
        ],
        "mechanical_evidence": {
            "model": "GNM",
            "cutoff": cutoff,
            "pbc": False,
            "mode_count": assessment.n_modes,
            "node_count": len(nodes),
            "raw_prs_units": response.metadata["units"],
            "site_source_atoms": features.site.source_atoms,
            "unmapped_site_atoms": features.site.unmapped_site_atoms,
            "receivers": [
                {"receptor_atom": prepared_keys[row.atom_index], **asdict(row)}
                for row in features.site.receivers
            ],
        },
        "pharmacophores": hypothesis_report,
        "pose": {
            **pose_artifact,
            "pose_id": pose_id,
            "deposited_component": ligand,
            "atom_map": [
                {
                    "deposited_index": atom,
                    "pose_index": local,
                    "identity": bound_keys[atom],
                }
                for local, atom in enumerate(ligand_atoms)
            ],
            "template": template,
            "template_provenance": ligand_provenance,
            "status": "evaluated" if fits.evaluations else "no_hypotheses",
            "evaluations": [asdict(row) for row in fits.evaluations],
        },
    }


def replay(structures, output):
    """Write the candidate replay and its prepared BTS handoff control."""
    content = _PROTOCOL.read_bytes()
    protocol = json.loads(content)
    functional = json.loads(
        _pinned_bytes(_FUNCTIONAL_PROTOCOL, protocol["functional_protocol_sha256"])
    )
    output.mkdir(parents=True)
    structural = _structural_report(structures, output, protocol, functional)
    function = _functional_report(
        functional, structural["candidate_id"], structural["site_id"]
    )
    control = output / "bts-control"
    replay_tctim(structures, control)
    control_report = control / "handoff.json"
    report = {
        "protocol_sha256": sha256(content).hexdigest(),
        "protocol": protocol,
        "structure": structural,
        "functional": function,
        "positive_handoff_control": {
            "report": str(control_report.relative_to(output)),
            "sha256": sha256(control_report.read_bytes()).hexdigest(),
        },
        "runtime": {
            package: version(package)
            for package in (
                "allomt",
                "molsysmt",
                "elastnetmt",
                "pharmacophoremt",
                "pyunitwizard",
                "pdbfixer",
                "rdkit",
            )
        },
    }
    with (output / "handoff.json").open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--structures", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    replay(args.structures, args.output)
