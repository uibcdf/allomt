"""Replay state-dependent BB pocket selection on deposited PTP1B structures."""

import argparse
import json
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
import numpy as np
import pharmacophoremt
import pyunitwizard as puw
import topomt
from pharmacophoremt.modeler import get_features
from replay_tctim_handoff import _atom_keys, _export_hypotheses, _prepare_chain

from allomt import (
    EnsemblePocketFootprint,
    EnsembleSiteCandidate,
    EnsembleSiteCriterion,
    EnsembleSiteObjective,
    ReceptorContext,
    RouteContactEnsemble,
    RouteContactFrame,
    RouteFamily,
    SiteFrameAvailability,
    capture_ensemble_site_features,
    compare_ensemble_routes,
    select_ensemble_sites,
)

_INPUTS = {
    "apo": ("1SUG", "27e1a7f14fcc4aec9fa02e188fea7ce89971b8c2a70f0ce84a3411a5bbb7d4e3"),
    "BB2": ("1T49", "f834c9a63c4db8be2e0bb19ff1f7fb1fccf783094545c027d889acaebdaccf12"),
    "BB3": ("1T4J", "0b80e135d99398b1c956742e01f875c3f637141f8dd627eb4aff94f9bf147166"),
}
_CHAIN = 'chain_id == "A" and group_type == "amino acid"'
_SITE = "BB allosteric pocket"
_ROUTE_FAMILY = "BB ligand footprint to WPD loop"
_DETECTOR = {"method": "fpocket4", "implementation": "native"}
_FOOTPRINT_COVERAGE = 0.70
_REFERENCE_DISTANCE = "4.5 angstrom"
_ROUTE_DISTANCE = "8 angstrom"
_ROUTES = {
    "via 191 and 176": (193, 191, 176, 179, 181),
    "via 189 and 185": (193, 189, 187, 185, 179, 181),
}


def _load(directory):
    deposited = {}
    for label, (pdb, expected_hash) in _INPUTS.items():
        path = directory / f"{pdb}.pdb"
        if sha256(path.read_bytes()).hexdigest() != expected_hash:
            raise ValueError(f"{path} does not match the pinned structure")
        deposited[label] = msm.convert(
            path, to_form="molsysmt.MolSys", structure_indices=0
        )
    return deposited


def _prepare_bb3(protein):
    terminal = msm.build.add_missing_terminal_cappings(
        protein, selection='group_id == "282"', keep_ids=True, return_report=True
    )
    prepared = _prepare_chain(terminal["molecular_system"])
    deposited_keys, prepared_keys = _atom_keys(protein), _atom_keys(prepared)
    prepared_atoms = {key: index for index, key in enumerate(prepared_keys)}
    generated = set(prepared_keys) - set(deposited_keys)
    if (
        len(prepared_atoms) != len(prepared_keys)
        or len(set(deposited_keys)) != len(deposited_keys)
        or generated != {("A", "282", "MET", "OXT")}
    ):
        raise ValueError("preparation must add only the declared terminal oxygen")
    mapping = [prepared_atoms[key] for key in deposited_keys]
    original, completed = (
        puw.get_value(msm.get(system, element="atom", coordinates=True), to_unit="nm")
        for system in (protein, prepared)
    )
    np.testing.assert_array_equal(original, completed[:, mapping, :])
    return prepared, {
        "terminal_completion": "MolSysMT native uncapped C terminus at A:MET282",
        "added_atom": next(iter(generated)),
        "prepared_atom_count": len(prepared_keys),
        "unchanged_deposited_atoms": len(mapping),
        "chemical_template": "HIE, ammonium N terminus, carboxylate C terminus",
    }


def _reference_footprint(bb2):
    keys = _atom_keys(bb2)
    (contacts,) = msm.structure.get_contacts(
        bb2,
        selection='group_name == "892" and atom_type != "H"',
        selection_2=f'({_CHAIN}) and atom_type != "H"',
        threshold=_REFERENCE_DISTANCE,
        output_type="pairs",
        output_indices="atom",
        pbc=False,
    )
    footprint = {keys[index][:3] for _, index in contacts}
    if len(footprint) != 14:
        raise ValueError(
            "BB2 contacts do not recover the declared 14-residue footprint"
        )
    return footprint


def _contexts(proteins):
    return {
        label: ReceptorContext(
            source_id=f"{_INPUTS[label][0]}/chain A/{'completed C terminus and template' if label == 'BB3' else 'deposited protein'}",
            assembly="PTP1B chain A",
            atom_groups=tuple(msm.get(system, element="atom", group_index=True)),
        )
        for label, system in proteins.items()
    }


def _observe_pocket(label, system, receptor, reference_groups):
    topography = topomt.get_topography(system, structure_index=0, **_DETECTOR)
    keys = _atom_keys(system)
    best_id, best_atoms, best_overlap = None, (), set()
    for pocket_id, pocket in sorted(topography.items()):
        atoms = tuple(int(atom) for atom in pocket.atom_indices)
        overlap = reference_groups & {keys[atom][:3] for atom in atoms}
        if len(overlap) > len(best_overlap):
            best_id, best_atoms, best_overlap = pocket_id, atoms, overlap
    missing = reference_groups - {key[:3] for key in keys}
    coverage = len(best_overlap) / len(reference_groups)
    available = None if missing else coverage >= _FOOTPRINT_COVERAGE
    footprint = (
        EnsemblePocketFootprint(label, receptor, best_id, best_atoms)
        if available
        else None
    )
    observation = SiteFrameAvailability(
        receptor, {0: available}, "TopoMT native fpocket4, BB2 contact-residue coverage"
    )
    return (
        observation,
        footprint,
        {
            "detected_pockets": len(topography),
            "best_pocket": best_id,
            "native_atom_indices": best_atoms,
            "overlap": sorted(best_overlap),
            "missing_reference_residues": sorted(missing),
            "coverage": coverage,
            "available": available,
        },
    )


def _routes(proteins, contexts, *, withhold_bb3=False):
    route_residues = set().union(*_ROUTES.values())
    ca_atoms = {}
    for label, system in proteins.items():
        ca_atoms[label] = {
            int(number): atom
            for atom, (_, number, _, name) in enumerate(_atom_keys(system))
            if name == "CA" and int(number) in route_residues
        }
    reference = ca_atoms["BB2"]
    ensembles = {}
    for label, system in proteins.items():
        ca = ca_atoms[label]
        atoms = tuple(ca.values())
        residues = dict(zip(atoms, ca, strict=True))
        (pairs,) = msm.structure.get_contacts(
            system,
            selection=list(atoms),
            threshold=_ROUTE_DISTANCE,
            output_type="pairs",
            output_indices="atom",
            pbc=False,
        )
        contacts = tuple(
            (int(i), int(j)) for i, j in pairs if abs(residues[i] - residues[j]) > 1
        )
        frame = (
            RouteContactFrame(0, (), observed_atoms=())
            if withhold_bb3 and label == "BB3"
            else RouteContactFrame(0, contacts)
        )
        ensembles[label] = RouteContactEnsemble(
            contexts[label],
            atoms,
            (frame,),
            "C-alpha distances within 8 angstrom, excluding consecutive residues",
            "one unit-weight deposited frame per condition",
            tuple(reference[number] for number in ca),
        )
    return compare_ensemble_routes(
        ensembles,
        reference=contexts["BB2"],
        routes={
            label: tuple(reference[n] for n in path) for label, path in _ROUTES.items()
        },
        baseline="apo",
        route_families={_ROUTE_FAMILY: RouteFamily(tuple(_ROUTES))},
    )


def _objectives():
    access = (
        EnsembleSiteCriterion("availability", "BB3", minimum=1, minimum_coverage=1),
        EnsembleSiteCriterion(
            "availability", "BB3", minimum=1, minimum_coverage=1, comparator="apo"
        ),
    )
    joint = (
        EnsembleSiteCriterion("simultaneous", "BB3", minimum=1, minimum_coverage=1),
        EnsembleSiteCriterion(
            "simultaneous", "BB3", minimum=1, minimum_coverage=1, comparator="apo"
        ),
    )
    return {
        "accessibility": EnsembleSiteObjective("BB3", access),
        "joint": EnsembleSiteObjective("BB3", access + joint),
    }


def _decision_record(result):
    decision = result.decisions[_SITE]
    return {
        "selected": result.selected,
        "status": decision.status,
        "criteria": [asdict(criterion) for criterion in decision.criteria],
        "ensemble_support": {
            label: {
                "source_id": row.receptor.source_id,
                "availability": asdict(row.site_available),
                "route": asdict(row.route_available),
                "simultaneous": asdict(row.simultaneous),
                "joint_frames": row.simultaneous_structure_indices,
            }
            for label, row in decision.evidence.ensembles.items()
        },
        "handoff_frames": [row.receptor.structure_index for row in decision.handoffs],
    }


def replay(structures, output):
    """Run the observed contrast and a withheld-route control, and export native models."""
    deposited = _load(structures)
    proteins = {
        label: msm.extract(system, selection=_CHAIN)
        for label, system in deposited.items()
    }
    proteins["BB3"], preparation = _prepare_bb3(proteins["BB3"])
    contexts = _contexts(proteins)
    reference = _reference_footprint(deposited["BB2"])
    observations, footprints, detector_results = {}, [], {}
    for label, system in proteins.items():
        observed, footprint, detail = _observe_pocket(
            label, system, contexts[label], reference
        )
        observations[label], detector_results[label] = observed, detail
        if footprint is not None:
            footprints.append(footprint)
    candidate = EnsembleSiteCandidate(
        _SITE,
        "at least 70% of BB2 heavy-atom contact residues observed in one pocket",
        _ROUTE_FAMILY,
        observations,
        tuple(footprints),
    )
    results, routes = {}, {}
    for label, withheld in (("observed", False), ("withheld_BB3_route", True)):
        route_evidence = _routes(proteins, contexts, withhold_bb3=withheld)
        routes[label] = {
            cohort: {
                name: asdict(support) for name, support in row.route_support.items()
            }
            for cohort, row in route_evidence.ensembles.items()
        }
        results[label] = {
            name: select_ensemble_sites(
                route_evidence, (candidate,), objective=objective
            )
            for name, objective in _objectives().items()
        }

    selected = results["observed"]["joint"]
    bb3 = contexts["BB3"]
    features = capture_ensemble_site_features(
        proteins["BB3"],
        selected,
        site_id=_SITE,
        source_id=bb3.source_id,
        structure_index=bb3.structure_index,
        capture=get_features,
        families=["aromatic ring"],
    )
    hypotheses, exports = _export_hypotheses(features, output, "1T4J-BB3")
    if not hypotheses.models:
        raise ValueError("the selected footprint did not produce native hypotheses")
    keys = _atom_keys(proteins["BB3"])
    handoff = {
        "source": bb3.source_id,
        "structure_index": bb3.structure_index,
        "chemical_state": bb3.chemical_state,
        "pocket": features.footprint.pocket_id,
        "selected_atom_indices": features.inventory["selected_atom_indices"],
        "selected_atom_identities": [
            keys[index] for index in features.inventory["selected_atom_indices"]
        ],
        **exports,
    }
    return {
        "inputs": _INPUTS,
        "providers": {
            provider.__name__: provider.__version__
            for provider in (msm, topomt, pharmacophoremt)
        },
        "preparation": preparation,
        "detector": _DETECTOR,
        "reference_residues": sorted(reference),
        "reference_contact_distance": _REFERENCE_DISTANCE,
        "pocket_reference_coverage_threshold": _FOOTPRINT_COVERAGE,
        "pocket_observations": detector_results,
        "route_residues": _ROUTES,
        "route_contact_distance": _ROUTE_DISTANCE,
        "route_support": routes,
        "decisions": {
            experiment: {
                name: _decision_record(result) for name, result in methods.items()
            }
            for experiment, methods in results.items()
        },
        "handoff": handoff,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--structures", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    report = replay(args.structures, args.output)
    (args.output / "report.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
