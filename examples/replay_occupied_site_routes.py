"""Replay the predefined Abl helix relay in occupied myristoyl pockets."""

import argparse
import json
from dataclasses import asdict, dataclass
from hashlib import sha256
from itertools import islice
from pathlib import Path

import molsysmt as msm
import networkx as nx
import pyunitwizard as puw
from replay_ensemble_site_panel import (
    _load,
    _nodes,
    _objective,
    _protein_selection,
    _receptor,
    _residue_contacts,
    _route_edges,
    _summary,
)
from replay_tctim_handoff import _atom_keys

from allomt import (
    EnsembleSiteCandidate,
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
    / "devguide/validation/occupied_site_route_protocol.json"
)
_SITE = "Abl myristoyl pocket"


@dataclass(frozen=True)
class _AblReplayInputs:
    reference: ReceptorContext
    paths: dict[str, tuple[int, ...]]
    references: tuple[EnsembleSitePanelReference, ...]
    ensembles: dict[str, RouteContactEnsemble]
    candidate: EnsembleSiteCandidate
    diagnostics: dict
    metadata: dict


def _axes(protein, entry, bounds):
    offset = entry["author_to_reference_offset"]
    native, mapped = {}, {}
    for key, atom in _nodes(protein).items():
        _, author, name = key
        reference_number = int(author) + offset
        if bounds[0] <= reference_number <= bounds[1]:
            identity = (reference_number, name)
            if identity in mapped:
                raise ValueError(f"duplicate C-alpha correspondence for {identity}")
            native[key] = atom
            mapped[identity] = atom
    return native, mapped


def _distance(system, left, right):
    distances = msm.structure.get_distances(
        system, selection=[left], selection_2=[right], structure_indices=0, pbc=False
    )
    return float(puw.get_value(distances, to_unit="angstrom").item())


def _occupied(full_structure, entry, settings):
    chain, ligand = entry["chain"], entry["pocket_ligand"]
    selection = (
        f'chain_id == "{chain}" and group_name == "{ligand}" and atom_type != "H"'
    )
    atoms = msm.select(full_structure, selection=selection)
    if len(atoms) == 0:
        return None, ()
    contacts = _residue_contacts(
        full_structure,
        list(atoms),
        f'({_protein_selection(chain)}) and atom_type != "H"',
        settings["ligand_contact_angstrom"],
    )
    keys = _atom_keys(full_structure)
    observed = {
        (int(keys[atom][1]) + entry["author_to_reference_offset"], keys[atom][2])
        for _, atom in contacts
    }
    confirmed = sorted(observed & {tuple(key) for key in settings["anchors"]})
    return len(confirmed) >= settings["minimum_anchor_contacts"], confirmed


def _nominate_paths(system, native, mapped, settings):
    origin, relay, receiver = (
        mapped[tuple(settings[key])] for key in ("origin", "relay", "receiver")
    )
    graph = nx.Graph()
    graph.add_nodes_from(sorted(native.values()))
    graph.add_edges_from(
        _route_edges(system, native, settings["maximum_upstream_ca_distance_angstrom"])
    )
    graph.remove_node(receiver)
    upstream = tuple(
        islice(
            nx.shortest_simple_paths(graph, origin, relay), settings["number_of_paths"]
        )
    )
    if len(upstream) != settings["number_of_paths"]:
        raise ValueError("the template lacks the required upstream alternatives")
    return {
        f"relay path {number}": (*path, receiver)
        for number, path in enumerate(upstream, 1)
    }, _distance(system, relay, receiver)


def _evaluate_frame(protein, native, mapped, route, cutoff):
    relay, receiver = (mapped.get(tuple(route[key])) for key in ("relay", "receiver"))
    contacts = list(
        _route_edges(protein, native, route["maximum_upstream_ca_distance_angstrom"])
    )
    if receiver is not None:
        contacts = [edge for edge in contacts if receiver not in edge]
    distance = None
    if relay is not None and receiver is not None:
        distance = _distance(protein, relay, receiver)
        if distance <= cutoff:
            contacts.append((relay, receiver))
    return RouteContactFrame(0, contacts), distance


def _prepare_inputs(directory, manifest):
    manifest_bytes = manifest.read_bytes()
    protocol = json.loads(manifest_bytes)
    template = protocol["template"]
    route = protocol["route"]
    bounds = protocol["kinase_residue_range"]
    template_protein = msm.extract(
        _load(directory, template), selection=_protein_selection(template["chain"])
    )
    reference = _receptor(template_protein, template["pdb"], template["chain"])
    native, mapped = _axes(template_protein, template, bounds)
    paths, native_distance = _nominate_paths(template_protein, native, mapped, route)
    cutoff = native_distance + route["template_relay_tolerance_angstrom"]

    entries, ensembles, availability, diagnostics = [], {}, {}, {}
    for entry in protocol["cases"]:
        label, chain = entry["pdb"], entry["chain"]
        source = _load(directory, entry)
        protein = msm.extract(source, selection=_protein_selection(chain))
        receptor = _receptor(protein, label, chain)
        original, aligned = _axes(protein, entry, bounds)
        aligned = {key: atom for key, atom in aligned.items() if key in mapped}
        retained_atoms = set(aligned.values())
        original = {
            key: atom for key, atom in original.items() if atom in retained_atoms
        }
        frame, distance = _evaluate_frame(protein, original, aligned, route, cutoff)
        ensembles[label] = RouteContactEnsemble(
            receptor,
            tuple(aligned.values()),
            (frame,),
            "predeclared C-alpha relay with template-derived terminal distance",
            "one unit-weight deposited receptor frame",
            tuple(mapped[key] for key in aligned),
        )
        observed, anchors = _occupied(source, entry, protocol["occupancy"])
        availability[label] = SiteFrameAvailability(
            receptor,
            {0: observed},
            f"{label} chain {chain}, deposited {entry['pocket_ligand']} contacts at the myristoyl site",
        )
        entries.append(
            EnsembleSitePanelReference(
                label,
                "ABL",
                _SITE,
                _objective(label, protocol["criterion"]),
                entry["expected"],
                entry["source"],
                entry["rationale"],
            )
        )
        diagnostics[label] = {
            "chain": chain,
            "intervention": entry["intervention"],
            "orthosteric_ligand": entry["orthosteric_ligand"],
            "confirmed_pocket_contacts": anchors,
            "missing_route_landmarks": [
                role
                for role in ("origin", "relay", "receiver")
                if tuple(route[role]) not in aligned
            ],
            "relay_distance_angstrom": distance,
            "relay_proximity_supported": None
            if distance is None
            else distance <= cutoff,
        }

    candidate = EnsembleSiteCandidate(
        _SITE,
        "deposited ligand with a fixed myristoyl pocket contact",
        protocol["family"],
        availability,
    )
    identity = {atom: key for key, atom in mapped.items()}
    metadata = {
        "protocol_sha256": sha256(manifest_bytes).hexdigest(),
        "providers": {
            "molsysmt": msm.__version__,
            "networkx": nx.__version__,
            "pyunitwizard": puw.__version__,
        },
        "template_relay_distance_angstrom": native_distance,
        "relay_maximum_angstrom": cutoff,
        "routes": {
            name: [identity[atom] for atom in path] for name, path in paths.items()
        },
    }
    return _AblReplayInputs(
        reference, paths, tuple(entries), ensembles, candidate, diagnostics, metadata
    )


def replay(directory, manifest=_MANIFEST):
    """Evaluate the occupancy and fixed relay geometry on the same deposits."""
    data = _prepare_inputs(directory, manifest)
    comparison = compare_ensemble_routes(
        data.ensembles,
        reference=data.reference,
        routes=data.paths,
        route_families={data.candidate.route_family: RouteFamily(tuple(data.paths))},
    )
    observation = EnsembleSitePanelObservation(comparison, data.candidate)
    panel = evaluate_ensemble_site_panel(
        data.references,
        observations={row.case_id: observation for row in data.references},
    )
    return {
        **data.metadata,
        "cases": [
            {
                "reference": asdict(row.reference),
                "accessibility_only": row.accessibility_only,
                "joint": row.joint,
                "criteria": [asdict(criterion) for criterion in row.decision.criteria],
                "route_support": {
                    name: asdict(support)
                    for name, support in comparison.ensembles[
                        row.reference.case_id
                    ].route_support.items()
                },
                **data.diagnostics[row.reference.case_id],
            }
            for row in panel.cases
        ],
        "accessible_summary": _summary(panel.accessible_summary),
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
