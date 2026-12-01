"""Replay route-contact support on villin frames or the mapped TcTIM structures."""

import argparse
import json
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
import numpy as np
from evaluate_design_panel import _atom_labels, _load_structure

from allomt import (
    ReceptorContext,
    RouteContactEnsemble,
    RouteContactFrame,
    RouteFamily,
    SiteFrameAvailability,
    compare_ensemble_routes,
    compare_ensemble_site_availability,
)

_CUTOFF = "0.8 nm"
_CONTACTS = f"C-alpha distance cutoff {_CUTOFF} with isolated boundaries"
_FAMILY = "candidate routes"
_MINIMUM_FOOTPRINT_COVERAGE = 0.8


def _contacts(system, nodes, frames):
    return msm.structure.get_contacts(
        system,
        selection=nodes,
        structure_indices=frames,
        threshold=_CUTOFF,
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )


def _contact_frames(system, nodes, frames):
    coordinates = msm.get(
        system,
        element="atom",
        selection=nodes,
        structure_indices=frames,
        coordinates=True,
    )
    available = np.isfinite(msm.pyunitwizard.get_value(coordinates, to_unit="nm")).all(
        axis=-1
    )
    complete = tuple(
        frame for frame, mask in zip(frames, available, strict=True) if mask.all()
    )
    known_pairs = (
        dict(zip(complete, _contacts(system, nodes, complete), strict=True))
        if complete
        else {}
    )
    for frame, mask in zip(frames, available, strict=True):
        if frame in known_pairs:
            yield RouteContactFrame(frame, known_pairs[frame])
        else:
            observed = tuple(
                atom for atom, present in zip(nodes, mask, strict=True) if present
            )
            (pairs,) = (
                _contacts(system, observed, (frame,)) if len(observed) > 1 else ((),)
            )
            yield RouteContactFrame(frame, pairs, observed_atoms=observed)


def _digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def _compare(ensembles, reference, paths, baseline, route_family):
    families = {}
    if route_family:
        intermediates = tuple(
            dict.fromkeys(path[1] for path in paths.values() if len(path) > 2)
        )
        families[_FAMILY] = RouteFamily(tuple(paths), intermediates)
    return compare_ensemble_routes(
        ensembles,
        reference=reference,
        routes=paths,
        baseline=baseline,
        route_families=families,
    )


def _villin(route_family, site_availability):
    fixture = msm.systems["chicken villin HP35"]
    topology = fixture["traj_chicken_villin_HP35_solvated.h5msm"]
    trajectory = fixture["traj_chicken_villin_HP35_solvated.dcd"]
    system = msm.convert([topology, trajectory], to_form="molsysmt.MolSys")
    topology_sha, trajectory_sha = _digest(topology), _digest(trajectory)
    fields, keys = _atom_labels(system)
    reference = ReceptorContext(
        f"{topology_sha}:{trajectory_sha}",
        "chain A",
        tuple(fields["group_index"]),
        chemical_state="solvated villin",
    )
    ca = {
        number: atom
        for atom, (chain, number, _) in enumerate(keys)
        if chain == "A" and fields["atom_name"][atom] == "CA"
    }
    paths = {
        f"via A {middle}": (ca["44"], ca[middle], ca["51"]) for middle in ("54", "48")
    }
    nodes = tuple(sorted(set().union(*paths.values())))
    count = msm.get(system, n_structures=True)
    midpoint = count // 2
    windows = {
        "first half": tuple(range(midpoint)),
        "second half": tuple(range(midpoint, count)),
    }
    ensembles = {
        label: RouteContactEnsemble(
            reference,
            nodes,
            _contact_frames(system, nodes, frames),
            _CONTACTS,
            "unit weights on the declared frame window",
        )
        for label, frames in windows.items()
    }
    evidence = _compare(ensembles, reference, paths, "first half", route_family)
    inputs = {"topology_sha256": topology_sha, "trajectory_sha256": trajectory_sha}
    geometry = None
    if site_availability:
        marker = tuple(sorted((ca["43"], ca["52"])))
        observations = {
            label: SiteFrameAvailability(
                reference,
                {
                    row.structure_index: len(row.contacts) > 0
                    if row.observed_atoms is None
                    else None
                    for row in _contact_frames(system, marker, frames)
                },
                f"MolSysMT {msm.__version__} C-alpha contacts on the same original frames",
            )
            for label, frames in windows.items()
        }
        geometry = _site_route_support(
            evidence,
            "villin geometric control",
            f"C-alpha contact between chain A residues 43 and 52 at {_CUTOFF}",
            observations,
            {"marker_residues": [keys[atom] for atom in marker]},
        )
    return evidence, inputs, keys, geometry


def _tctim(structures, mechanism_report, site_id, route_family, site_availability):
    raw = mechanism_report.read_bytes()
    report = json.loads(raw)
    mechanism = report["site_mechanisms"][site_id]
    reference = ReceptorContext(**mechanism["receptor"])
    paths = {}
    for config in mechanism["communication"]["configurations"]:
        state, model = mechanism["communication_labels"][config["label"]]
        if model == "8 angstrom, 5 modes":
            paths[f"{state} leading route"] = tuple(config["paths"][0])
    preferred = report["preferred_state"]
    if set(paths) != {f"{item['pdb']} leading route" for item in report["inputs"]}:
        raise ValueError(
            "the mechanism report must contain both states at the declared setting"
        )
    reference_nodes = set().union(*paths.values())
    mapped = report["residue_matched_state_priorities"]["alternative_atom_maps"]
    labels = report["mechanism_reference_labels"]
    ensembles, contexts = {}, {}
    for item in report["inputs"]:
        label = item["pdb"]
        system = _load_structure(structures, item)
        fields, keys = _atom_labels(system)
        receptor = ReceptorContext(
            item["sha256"],
            reference.assembly,
            tuple(fields["group_index"]),
            chemical_state=label,
        )
        if label == preferred:
            if receptor != reference:
                raise ValueError(
                    "the reference structure must preserve the mechanism atom axis"
                )
            correspondence = {atom: atom for atom in reference_nodes}
        else:
            correspondence = {
                mapped[label][str(atom)]: atom for atom in reference_nodes
            }
        nodes = tuple(sorted(correspondence))
        aligned = tuple(correspondence[atom] for atom in nodes)
        if any(
            fields["atom_name"][atom] != "CA" or list(keys[atom]) != labels[str(ref)]
            for atom, ref in zip(nodes, aligned, strict=True)
        ):
            raise ValueError(
                "structure residue labels must match the mechanism reference"
            )
        ensembles[label] = RouteContactEnsemble(
            receptor,
            nodes,
            _contact_frames(system, nodes, (0,)),
            _CONTACTS,
            "unit weight on the deposited structure",
            reference_atoms=aligned,
        )
        if site_availability:
            contexts[label] = (system, receptor, fields, keys)
    evidence = _compare(ensembles, reference, paths, preferred, route_family)
    inputs = {
        "site_id": site_id,
        "mechanism_sha256": sha256(raw).hexdigest(),
        "structures": report["inputs"],
    }
    geometry = None
    if site_availability:
        preferred_keys = contexts[preferred][3]
        footprint = {
            preferred_keys[atom] for atom in mechanism["site"]["preferred_atoms"]
        }
        geometry = _tctim_site_geometry(evidence, contexts, site_id, footprint)
    return (
        evidence,
        inputs,
        {int(atom): tuple(names) for atom, names in labels.items()},
        geometry,
    )


def _tctim_site_geometry(evidence, contexts, site_id, footprint):
    import topomt

    observations, details = {}, {}
    for label, (system, receptor, fields, keys) in contexts.items():
        chains = " or ".join(
            f"chain_id == {json.dumps(chain)}" for chain in receptor.assembly.split("+")
        )
        pockets = topomt.get_topography(
            system,
            selection=f'group_type == "amino acid" and ({chains})',
            structure_index=0,
            method="fpocket4",
            implementation="native",
        )
        covered = {
            key
            for kind, key in zip(fields["group_type"], keys, strict=True)
            if kind == "amino acid"
        }
        missing = footprint - covered
        overlaps = {
            name: len(
                footprint.intersection(keys[atom] for atom in pocket.atom_indices)
            )
            / len(footprint)
            for name, pocket in pockets.items()
        }
        best = max(overlaps, key=overlaps.get, default=None)
        coverage = overlaps.get(best, 0.0)
        available = None if missing else coverage >= _MINIMUM_FOOTPRINT_COVERAGE
        observations[label] = SiteFrameAvailability(
            receptor,
            {0: available},
            f"TopoMT {topomt.__version__}, fpocket4 native at original frame 0",
        )
        details[label] = {
            "best_pocket": best,
            "footprint_overlap": coverage,
            "missing_residues": sorted(missing),
        }
    return _site_route_support(
        evidence,
        site_id,
        f"One detected pocket includes at least {_MINIMUM_FOOTPRINT_COVERAGE:.0%} of the fixed footprint's residues",
        observations,
        {"footprint_residues": sorted(footprint), "detected": details},
    )


def _site_route_support(evidence, site_id, definition, observations, details):
    options = {
        "site_id": site_id,
        "site_definition": definition,
        "route_family": _FAMILY,
        "availability": observations,
    }
    return {
        "observation_details": details,
        "unmasked": asdict(compare_ensemble_site_availability(evidence, **options)),
        "masks": {
            atom: asdict(
                compare_ensemble_site_availability(evidence, **options, mask_atom=atom)
            )
            for atom in evidence.route_families[_FAMILY].definition.mask_atoms
        },
    }


def main(
    case,
    output,
    *,
    structures=None,
    mechanism_report=None,
    site_id="POC-16/1",
    route_family=False,
    site_availability=False,
):
    if output.exists():
        raise FileExistsError(output)
    route_family = route_family or site_availability
    if case == "villin":
        result, inputs, labels, geometry = _villin(route_family, site_availability)
    else:
        if structures is None or mechanism_report is None:
            raise ValueError(
                "TcTIM requires pinned structures and a state mechanism report"
            )
        result, inputs, labels, geometry = _tctim(
            structures, mechanism_report, site_id, route_family, site_availability
        )
    analysis = asdict(result)
    if not route_family:
        del analysis["route_families"]
    report = {
        "case": case,
        "inputs": inputs,
        "molsysmt_version": msm.__version__,
        "route_residues": {
            label: [labels[atom] for atom in path]
            for label, path in result.routes.items()
        },
        "analysis": analysis,
    }
    if route_family:
        report["mask_residues"] = {
            atom: labels[atom]
            for family in result.route_families.values()
            for atom in family.definition.mask_atoms
        }
    if geometry is not None:
        report["site_route_support"] = geometry
    payload = json.dumps(report, indent=2, sort_keys=True, allow_nan=False)
    with output.open("x", encoding="utf-8") as stream:
        stream.write(payload + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("villin", "tctim"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--structures", type=Path)
    parser.add_argument("--mechanism-report", type=Path)
    parser.add_argument("--site", default="POC-16/1")
    parser.add_argument(
        "--route-family",
        action="store_true",
        help="report joint support and single-intermediate masks",
    )
    parser.add_argument(
        "--site-availability",
        action="store_true",
        help="join the route family with a frame-specific site geometry observation",
    )
    args = parser.parse_args()
    main(
        args.case,
        args.output,
        structures=args.structures,
        mechanism_report=args.mechanism_report,
        site_id=args.site,
        route_family=args.route_family,
        site_availability=args.site_availability,
    )
