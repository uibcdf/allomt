"""Replay paired pocket decisions for deposited GCK and SHP2 conformers."""

import argparse
import json
from dataclasses import asdict
from hashlib import sha256
from itertools import islice
from pathlib import Path

import molsysmt as msm
import networkx as nx
from replay_tctim_handoff import _atom_keys

from allomt import (
    EnsembleSiteCandidate,
    EnsembleSiteCriterion,
    EnsembleSiteObjective,
    EnsembleSitePanelObservation,
    EnsembleSitePanelReference,
    ReceptorContext,
    RouteContactEnsemble,
    RouteContactFrame,
    RouteFamily,
    SiteFrameAvailability,
    compare_ensemble_routes,
    evaluate_ensemble_site_panel,
)

_MANIFEST = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/ensemble_site_panel_protocol.json"
)
_FAMILY = "pocket to functional residue"


def _load(directory, entry):
    path = directory / f"{entry['pdb']}.pdb"
    if sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
        raise ValueError(f"{path} does not match the frozen panel input")
    return msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)


def _protein_selection(chain):
    return f'chain_id == "{chain}" and group_type == "amino acid"'


def _residue_contacts(system, from_atoms, to_atoms, distance):
    (contacts,) = msm.structure.get_contacts(
        system,
        selection=from_atoms,
        selection_2=to_atoms,
        threshold=f"{distance} angstrom",
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    return contacts


def _contact_footprint(system, spec, manifest):
    chain, ligand = spec["chain"], spec["ligand"]
    keys = _atom_keys(system)
    contacts = _residue_contacts(
        system,
        f'chain_id == "{chain}" and group_name == "{ligand}" and atom_type != "H"',
        f'({_protein_selection(chain)}) and atom_type != "H"',
        manifest["ligand_contact_angstrom"],
    )
    return {keys[atom][:3] for _, atom in contacts}


def _nodes(system):
    return {
        key[:3]: atom for atom, key in enumerate(_atom_keys(system)) if key[3] == "CA"
    }


def _route_edges(system, nodes, distance):
    keys = {atom: identity for identity, atom in nodes.items()}
    edges = _residue_contacts(system, list(keys), None, distance)
    return tuple(
        sorted(
            (int(left), int(right))
            for left, right in edges
            if abs(int(keys[left][1]) - int(keys[right][1])) > 1
        )
    )


def _paths(system, nodes, spec, protocol):
    numbers = {identity[1]: atom for identity, atom in nodes.items()}
    start, end = (
        numbers[spec[field]] for field in ("site_residue", "receiver_residue")
    )
    graph = nx.Graph()
    graph.add_nodes_from(sorted(nodes.values()))
    graph.add_edges_from(_route_edges(system, nodes, protocol["route_angstrom"]))
    paths = tuple(
        islice(nx.shortest_simple_paths(graph, start, end), protocol["number_of_paths"])
    )
    if len(paths) != protocol["number_of_paths"]:
        raise ValueError("the template lacks the declared number of alternative routes")
    return {f"template route {i}": tuple(path) for i, path in enumerate(paths, 1)}


def _geometry(system, footprint, detector):
    import topomt

    pockets = topomt.get_topography(
        system,
        structure_index=0,
        method=detector["method"],
        implementation=detector["implementation"],
    )
    keys = _atom_keys(system)
    overlap, best = 0, None
    for label, pocket in sorted(pockets.items()):
        count = len(footprint & {keys[atom][:3] for atom in pocket.atom_indices})
        if count > overlap:
            overlap, best = count, label
    missing = sorted(footprint - {key[:3] for key in keys})
    available = (
        None
        if missing
        else overlap / len(footprint) >= detector["minimum_footprint_overlap"]
    )
    return available, {
        "best_pocket": best,
        "detected_pockets": len(pockets),
        "matched_residues": overlap,
        "template_residues": len(footprint),
        "missing_residues": missing,
    }


def _receptor(system, pdb, chain):
    return ReceptorContext(
        f"{pdb} protein atoms in chain {chain}",
        f"chain {chain}",
        tuple(msm.get(system, element="atom", group_index=True)),
    )


def _objective(label, criteria):
    return EnsembleSiteObjective(
        label,
        tuple(
            EnsembleSiteCriterion(
                measure,
                label,
                minimum=criteria["minimum_support"],
                minimum_coverage=criteria["minimum_coverage"],
            )
            for measure in ("availability", "simultaneous")
        ),
    )


def _structural_cases(directory, manifest, spec):
    chain = spec["chain"]
    raw_template = _load(directory, spec["template"])
    footprint = _contact_footprint(raw_template, spec, manifest)
    if not any(key[1] == spec["site_residue"] for key in footprint):
        raise ValueError("the frozen route origin must belong to the ligand footprint")
    selection = _protein_selection(chain)
    template = msm.extract(raw_template, selection=selection)
    reference = _receptor(template, spec["template"]["pdb"], chain)
    ref_nodes = _nodes(template)
    paths = _paths(template, ref_nodes, spec, manifest)
    families = {_FAMILY: RouteFamily(tuple(paths))}
    nodes_by_atom = {atom: key for key, atom in ref_nodes.items()}
    path_keys = {
        label: [nodes_by_atom[atom] for atom in path] for label, path in paths.items()
    }
    records = {}
    for case in spec["cases"]:
        label = case["pdb"]
        system = msm.extract(_load(directory, case), selection=selection)
        receptor = _receptor(system, label, chain)
        ca = {key: atom for key, atom in _nodes(system).items() if key in ref_nodes}
        frame = RouteContactFrame(
            0, _route_edges(system, ca, manifest["route_angstrom"])
        )
        contacts = RouteContactEnsemble(
            receptor,
            tuple(ca.values()),
            (frame,),
            f"C-alpha contacts within {manifest['route_angstrom']} angstrom excluding adjacent residues",
            "one unit-weight structure",
            tuple(ref_nodes[key] for key in ca),
        )
        comparison = compare_ensemble_routes(
            {label: contacts},
            reference=reference,
            routes=paths,
            route_families=families,
        )
        available, geometric = _geometry(system, footprint, manifest["detector"])
        candidate = EnsembleSiteCandidate(
            spec["id"],
            "native pocket coverage of a bound template footprint",
            _FAMILY,
            {
                label: SiteFrameAvailability(
                    receptor, {0: available}, "TopoMT native fpocket4"
                )
            },
        )
        key = f"{spec['id']}-{label}"
        benchmark = EnsembleSitePanelReference(
            key,
            spec["id"],
            spec["id"],
            _objective(label, manifest["criteria"]),
            case["expected"],
            case["source"],
            case["rationale"],
        )
        records[key] = (
            benchmark,
            EnsembleSitePanelObservation(comparison, candidate),
            {
                "geometry": geometric,
                "paths": {
                    name: asdict(support)
                    for name, support in comparison.ensembles[
                        label
                    ].route_support.items()
                },
            },
        )
    return records, {"footprint": sorted(footprint), "paths": path_keys}


def _control_cases(criteria):
    receptor = ReceptorContext("analytic three-residue system", "chain A", (0, 1, 2))
    first = RouteContactFrame(4, ((0, 1), (1, 2)))
    complete = RouteContactFrame(9, ())
    missing = RouteContactFrame(9, (), observed_atoms=())
    label = "control"
    examples = (
        (
            "together",
            "meets",
            "Pocket and route coexist in one of two equal-weight frames.",
            complete,
            {4: True, 9: False},
        ),
        (
            "separate",
            "fails",
            "Pocket and route are each observed on separate frames.",
            complete,
            {4: False, 9: True},
        ),
        (
            "withheld",
            "unresolved",
            "The route in the known available pocket frame is withheld.",
            missing,
            {4: False, 9: True},
        ),
    )
    for case_id, expected, rationale, last, availability in examples:
        comparison = compare_ensemble_routes(
            {
                label: RouteContactEnsemble(
                    receptor,
                    (0, 1, 2),
                    (first, last),
                    "declared analytic contacts",
                    "equal frame weights",
                )
            },
            reference=receptor,
            routes={"via one": (0, 1, 2), "direct": (0, 2)},
            route_families={_FAMILY: RouteFamily(("via one", "direct"))},
        )
        candidate = EnsembleSiteCandidate(
            label,
            "analytic pocket observations",
            _FAMILY,
            {label: SiteFrameAvailability(receptor, availability, "analytic control")},
        )
        reference = EnsembleSitePanelReference(
            case_id,
            "analytic",
            label,
            _objective(label, criteria),
            expected,
            "analytic control with independently declared observations",
            rationale,
        )
        yield (
            case_id,
            (reference, EnsembleSitePanelObservation(comparison, candidate), {}),
        )


def _summary(summary, methods=("joint", "accessibility_only")):
    report = asdict(summary)
    for method in methods:
        result = getattr(summary, method)
        report[method].update(
            resolved_references=result.resolved_references,
            correct_calls=result.correct_calls,
            resolved_reference_coverage=result.resolved_reference_coverage,
            agreement_among_calls=result.agreement_among_calls,
        )
    return report


def replay(directory, manifest=_MANIFEST):
    """Compare references and controls using a common observation per paired call."""
    import topomt

    blob = manifest.read_bytes()
    protocol = json.loads(blob)
    cases, templates = {}, {}
    for spec in protocol["systems"]:
        records, template = _structural_cases(directory, protocol, spec)
        cases.update(records)
        templates[spec["id"]] = template
    cases.update(_control_cases(protocol["criteria"]))
    bench = evaluate_ensemble_site_panel(
        (record[0] for record in cases.values()),
        observations={label: record[1] for label, record in cases.items()},
    )
    results = []
    for row in bench.cases:
        evidence = row.decision.evidence.ensembles[
            row.reference.objective.preferred_ensemble
        ]
        results.append(
            {
                "reference": asdict(row.reference),
                "joint": row.joint,
                "accessibility_only": row.accessibility_only,
                "criteria": [asdict(value) for value in row.decision.criteria],
                "joint_frames": evidence.simultaneous_structure_indices,
                **cases[row.reference.case_id][2],
            }
        )
    return {
        "protocol_sha256": sha256(blob).hexdigest(),
        "providers": {
            "molsysmt": msm.__version__,
            "networkx": nx.__version__,
            "topomt": topomt.__version__,
        },
        "templates": templates,
        "cases": results,
        "overall": _summary(bench.overall),
        "groups": {label: _summary(summary) for label, summary in bench.groups.items()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--structures", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    arguments = parser.parse_args()
    if arguments.output.exists():
        raise FileExistsError(arguments.output)
    report = replay(arguments.structures)
    with arguments.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
