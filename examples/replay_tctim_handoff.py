"""Replay the mapped BTS site handoff on the observed 1TCD dimer."""

import argparse
import json
from dataclasses import asdict, replace
from functools import partial
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
import numpy as np
import pyunitwizard as puw

from allomt import (
    ReceptorContext,
    assess_sites,
    capture_site_features,
    generate_site_pharmacophores,
)

_MANIFEST = (
    Path(__file__).resolve().parents[1] / "devguide/validation/design_panel.json"
)
_REFERENCE_SITE = "mapped BTS contacts"
_OBJECTIVES = ("positive_residue_selectivity", "positive_by_both_comparisons")
_PROTEIN = 'group_type == "amino acid" and chain_id in ["A", "B"]'
_PREPARATION = {
    "histidine_state": "HIE",
    "n_terminal_state": "ammonium",
    "c_terminal_state": "carboxylate",
}
_MODEL = {
    "selection": 'atom_name == "CA"',
    "cutoff": "10 angstrom",
    "engine": "vectorized",
    "pbc": False,
}
_PROFILE = {
    "receptor_profile": "donor_aromatic_faces",
    "donor_distances": ["2.8 angstrom"],
    "aromatic_distances": ["3.5 angstrom"],
    "radius": "1 angstrom",
    "max_hypotheses": 8,
}


def _load_structure(directory, entry):
    path = directory / f"{entry['pdb']}.pdb"
    if sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
        raise ValueError(f"{path} does not match the design manifest SHA-256")
    return msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)


def _atom_keys(system):
    return tuple(
        zip(
            *msm.get(
                system,
                element="atom",
                chain_id=True,
                group_id=True,
                group_name=True,
                atom_name=True,
            ),
            strict=True,
        )
    )


def _group_atom_keys(system):
    groups, names = msm.get(system, element="atom", group_index=True, atom_name=True)
    return tuple(zip(groups, names, strict=True))


def _prepare_chain(chain):
    names = msm.get(chain, element="group", group_name=True)
    template = msm.physchem.get_peptide_chemical_template(
        [_PREPARATION["histidine_state"] if name == "HIS" else name for name in names],
        n_terminal_state=_PREPARATION["n_terminal_state"],
        c_terminal_state=_PREPARATION["c_terminal_state"],
    )
    source_keys = _group_atom_keys(chain)
    template_keys = _group_atom_keys(template["template"])
    lookup = {key: index for index, key in enumerate(source_keys)}
    if len(lookup) != len(source_keys) or set(template_keys) != set(lookup):
        raise ValueError("chain atoms do not have a unique, exhaustive template map")
    result = msm.physchem.apply_chemical_template(
        chain,
        template=template["template"],
        atom_correspondence=[
            (index, lookup[key]) for index, key in enumerate(template_keys)
        ],
        template_provenance=template["template_provenance"],
    )
    return result["molecular_system"]


def _reference_groups(bound, case, contact_angstrom):
    ligand = msm.select(
        bound, selection=f'group_name == "{case["ligand"]}" and atom_type != "H"'
    )
    protein = msm.select(bound, selection=f"({_PROTEIN}) and atom_type != 'H'")
    (contacts,) = msm.structure.get_contacts(
        bound,
        selection=ligand,
        selection_2=protein,
        structure_indices=0,
        threshold=f"{contact_angstrom} angstrom",
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    keys = _atom_keys(bound)
    observed = {keys[receptor][:3] for _, receptor in contacts}
    if observed != {tuple(group) for group in case["reference_groups"]}:
        raise ValueError(
            "the BTS contacts do not reproduce the pinned reference groups"
        )
    correspondence = case["chain_maps"]["as_deposited"]
    return {(correspondence[chain], number, name) for chain, number, name in observed}


def _assess(system, source_id, sites, functional_atoms):
    import elastnetmt as enm

    receptor = ReceptorContext(
        source_id,
        "1TCD assembly 1, chains A+B",
        tuple(msm.get(system, element="atom", group_index=True)),
    )
    model = enm.GaussianNetworkModel(system, **_MODEL)
    node_positions = {int(atom): pos for pos, atom in enumerate(model.atom_indices)}
    response = model.perturbation_response(
        receivers=[node_positions[atom] for atom in functional_atoms],
        n_modes="all",
    )
    assessment = assess_sites(
        response,
        receptor=receptor,
        sites=sites,
        functional_atoms=functional_atoms,
        dci_baseline_sources=response.source_atoms,
    )
    return assessment, {
        "node_count": len(response.source_atoms),
        "raw_prs_units": response.metadata["units"],
    }


def _capture(system, assessment, site_id):
    from pharmacophoremt.modeler import get_features

    return capture_site_features(
        system,
        assessment,
        site_id=site_id,
        source_id=assessment.receptor.source_id,
        capture=get_features,
        families=["aromatic ring"],
    )


def _raw_control(raw, source_id, site_atoms, functional_atoms):
    assessment, _ = _assess(
        raw, source_id, {_REFERENCE_SITE: site_atoms}, functional_atoms
    )
    try:
        _capture(raw, assessment, _REFERENCE_SITE)
    except msm.StructuralInconsistencyError as error:
        if "Chemical graph analysis requires connectivity declared complete" in str(
            error
        ):
            return {"exception": type(error).__name__, "diagnostic": str(error)}
        raise
    raise AssertionError(
        "the deposited structure should fail the chemical feature check"
    )


def _map_to_prepared(atoms, prepared_by_deposited):
    if any(type(atom) is not int for atom in atoms) or len(set(atoms)) != len(atoms):
        raise ValueError("deposited atom indices must be distinct integers")
    try:
        return [prepared_by_deposited[atom] for atom in atoms]
    except KeyError as error:
        raise ValueError(
            f"deposited atom {error.args[0]} has no prepared protein correspondence"
        ) from error


def _shortlist_inputs(path, case, manifest_digest, deposited_atoms, functional_atoms):
    source = path.read_bytes()
    report = json.loads(source)
    if (
        report["case"] != case["id"]
        or report["manifest_sha256"] != manifest_digest
        or report["inputs"] != [case["apo"], case["bound"]]
        or report["preferred_state"] != case["apo"]["pdb"]
    ):
        raise ValueError("the shortlist report must use the pinned 1TCD/1SUX inputs")
    prepared_by_deposited = {int(atom): i for i, atom in enumerate(deposited_atoms)}
    receivers = _map_to_prepared(
        report["preferred_functional_atoms"], prepared_by_deposited
    )
    if set(receivers) != set(functional_atoms):
        raise ValueError("the shortlist report uses a different functional selection")

    site_evidence = {site["site_id"]: site for site in report["design_evidence"]}
    sites, objectives = {}, {}
    for label in _OBJECTIVES:
        shortlist = report["design_shortlists"][label]
        ranked = shortlist["ranked_site_ids"]
        ranked_ids = set(ranked)
        eligible_ids = {
            site_id
            for site_id, decision in shortlist["decisions"].items()
            if decision["status"] == "eligible"
        }
        if (
            len(ranked_ids) != len(ranked)
            or ranked_ids != shortlist["preferred_sites"].keys()
            or ranked_ids != eligible_ids
        ):
            raise ValueError(f"inconsistent ranked selections for {label}")
        outcome = {
            "objective": shortlist["objective"],
            "missing_configurations": shortlist["missing_configurations"],
            "decisions": shortlist["decisions"],
            "ranked_site_ids": ranked,
            "status": "no_eligible_site",
            "selected_site_id": None,
        }
        objectives[label] = outcome
        if not ranked:
            continue
        site_id = ranked[0]
        if site_id == _REFERENCE_SITE or shortlist["decisions"][site_id]["rank"] != 1:
            raise ValueError(f"invalid leading site for {label}")
        atoms = shortlist["preferred_sites"][site_id]
        if atoms != site_evidence[site_id]["preferred_atoms"]:
            raise ValueError(
                f"the selected footprint differs from the ranked evidence for {site_id}"
            )
        mapped = _map_to_prepared(atoms, prepared_by_deposited)
        if not mapped or sites.setdefault(site_id, mapped) != mapped:
            raise ValueError(f"inconsistent selections for {site_id}")
        outcome.update(
            status="selected",
            selected_site_id=site_id,
            scores=site_evidence[site_id]["scores"],
        )
        mechanism = report.get("site_mechanisms", {}).get(site_id)
        if mechanism is not None:
            outcome["ranking_mechanism_deposited_atoms"] = mechanism

    return sites, {
        "ranking_report": {"file": path.name, "sha256": sha256(source).hexdigest()},
        "score_unit": report["score_unit"],
        "compared_configurations": report["compared_configurations"],
        "minimum_site_group_coverage": report["minimum_site_group_coverage"],
        "preferred_control_regions_deposited_atoms": report[
            "preferred_control_regions"
        ],
        "objectives": objectives,
    }


def _site_record(site, model_evidence, deposited_atoms, keys):
    return {
        "site": {
            "id": site.site_id,
            "atoms": [
                {
                    "prepared_index": atom,
                    "deposited_index": int(deposited_atoms[atom]),
                    "identity": keys[atom],
                }
                for atom in site.site_atoms
            ],
        },
        "mechanical_evidence": {
            "model": "GNM",
            "configuration": _MODEL,
            "mode_count": "all",
            **model_evidence,
            "source_atoms": site.source_atoms,
            "unmapped_site_atoms": site.unmapped_site_atoms,
            "receivers": [asdict(receiver) for receiver in site.receivers],
        },
    }


def _export_hypotheses(inventory, output, prefix, *, profile=_PROFILE):
    from pharmacophoremt.io import load_json, to_json
    from pharmacophoremt.modeler import from_receptor_features

    result = generate_site_pharmacophores(
        inventory, generate=partial(from_receptor_features, **profile)
    )
    models, readbacks = [], []
    for index, model in enumerate(result.models, start=1):
        path = output / f"{prefix}-hypothesis-{index}.json"
        to_json(model, str(path))
        readback = load_json(str(path))
        interactions = [site.metadata for site in readback.interaction_sites]
        if interactions != [site.metadata for site in model.interaction_sites]:
            raise ValueError(
                "the native hypothesis lost receptor provenance on readback"
            )
        readbacks.append(readback)
        models.append(
            {
                "file": path.name,
                "sha256": sha256(path.read_bytes()).hexdigest(),
                "interactions": interactions,
            }
        )
    return replace(result, models=tuple(readbacks)), {
        "profile": profile,
        "features": [
            {"kind": feature["kind"], "atom_indices": feature["atom_indices"]}
            for feature in inventory.inventory["features"]
        ],
        "status": result.report["status"],
        "enumeration": result.report["enumeration"],
        "complete": result.complete,
        "models": models,
    }


def replay(structures, output, *, shortlist_report=None):
    """Replay the reference handoff, with optional recorded shortlist inputs."""
    manifest_bytes = _MANIFEST.read_bytes()
    manifest = json.loads(manifest_bytes)
    case = next(case for case in manifest["cases"] if case["id"] == "tctim")
    apo = _load_structure(structures, case["apo"])
    bound = _load_structure(structures, case["bound"])
    references = _reference_groups(
        bound, case, manifest["protocol"]["reference_contact_angstrom"]
    )
    deposited_atoms = msm.select(apo, selection=_PROTEIN)
    raw = msm.extract(apo, selection=deposited_atoms)
    keys = _atom_keys(raw)
    site_atoms = [i for i, key in enumerate(keys) if key[:3] in references]
    functional = {tuple(group) + ("CA",) for group in case["functional_groups"]}
    functional_atoms = [i for i, key in enumerate(keys) if key in functional]
    if {keys[i][:3] for i in site_atoms} != references or len(functional_atoms) != len(
        functional
    ):
        raise ValueError("the receptor is missing a site or functional group")
    sites = {_REFERENCE_SITE: site_atoms}
    shortlists = None
    if shortlist_report is not None:
        selected, shortlists = _shortlist_inputs(
            shortlist_report,
            case,
            sha256(manifest_bytes).hexdigest(),
            deposited_atoms,
            functional_atoms,
        )
        sites.update(selected)
    source = msm.merge(
        [
            _prepare_chain(msm.extract(raw, selection=f'chain_id == "{chain}"'))
            for chain in case["chains"]
        ]
    )

    output.mkdir(parents=True)
    prepared_path = output / "1TCD-prepared.h5msm"
    msm.convert(source, to_form="file:h5msm", output_filename=str(prepared_path))
    prepared = msm.convert(prepared_path, to_form="molsysmt.MolSys")
    prepared_digest = sha256(prepared_path.read_bytes()).hexdigest()
    if len(set(keys)) != len(keys) or _atom_keys(prepared) != keys:
        raise ValueError(
            "the prepared atom identities do not uniquely match the deposited protein"
        )
    np.testing.assert_array_equal(
        puw.get_value(
            msm.get(prepared, element="atom", coordinates=True), to_unit="nm"
        ),
        puw.get_value(msm.get(raw, element="atom", coordinates=True), to_unit="nm"),
    )
    connectivity = msm.get(prepared, connectivity_completeness=True)
    if connectivity != "complete":
        raise ValueError("the prepared dimer must have complete declared connectivity")

    assessment, model_evidence = _assess(
        prepared, prepared_digest, sites, functional_atoms
    )
    inventory = _capture(prepared, assessment, _REFERENCE_SITE)
    site = inventory.site
    if (
        len(site.source_atoms) != len(references)
        or site.unmapped_site_atoms
        or len(site.receivers) != len(functional_atoms)
        or any(
            row.finite_normalized_pairs != len(site.source_atoms) or row.dci is None
            for row in site.receivers
        )
    ):
        raise ValueError("the reference site assessment lacks full mechanical coverage")
    _, hypotheses = _export_hypotheses(inventory, output, "bts")
    if not hypotheses["models"]:
        raise ValueError("the prepared reference site must yield a native hypothesis")

    report = {
        "inputs": {
            "apo": case["apo"],
            "bound": case["bound"],
            "chain_map": "as_deposited",
        },
        "prepared": {
            "file": prepared_path.name,
            "sha256": prepared_digest,
            "chemistry": _PREPARATION,
            "atom_count": len(keys),
            "connectivity_completeness": connectivity,
        },
        "receptor": {
            "assembly": inventory.assessment.receptor.assembly,
            "frame": 0,
            "chemical_state": "reference",
        },
        **_site_record(site, model_evidence, deposited_atoms, keys),
        "pharmacophores": hypotheses,
        "deposited_control": _raw_control(
            raw, case["apo"]["sha256"], site_atoms, functional_atoms
        ),
    }
    if shortlists is not None:
        for label, outcome in shortlists["objectives"].items():
            site_id = outcome["selected_site_id"]
            if site_id is not None:
                selected_inventory = _capture(prepared, assessment, site_id)
                outcome.update(
                    _site_record(
                        selected_inventory.site, model_evidence, deposited_atoms, keys
                    )
                )
                _, outcome["pharmacophores"] = _export_hypotheses(
                    selected_inventory, output, label
                )
        report["shortlists"] = shortlists
    (output / "handoff.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--structures",
        type=Path,
        required=True,
        help="Directory containing 1TCD.pdb and 1SUX.pdb",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="New directory for the receptor, models and report",
    )
    parser.add_argument(
        "--shortlist-report",
        type=Path,
        help="The 1TCD/1SUX --design-shortlists report from prioritize_site_states.py",
    )
    args = parser.parse_args()
    replay(args.structures, args.output, shortlist_report=args.shortlist_report)
