"""Evaluate complete Abl routes against their common terminal relay."""

import argparse
import json
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path

from replay_ensemble_site_panel import _objective, _summary
from replay_occupied_site_routes import _MANIFEST, _prepare_inputs

from allomt import (
    EnsembleSitePanelObservation,
    EnsembleSitePanelReference,
    RouteContactFrame,
    RouteFamily,
    compare_ensemble_routes,
    evaluate_ensemble_site_relay_panel,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/ensemble_site_relay_panel_protocol.json"
)
_RELAY = "shared terminal relay"
_METHODS = ("joint", "relay_only", "accessibility_only")


def _control_frame(ensemble, paths, operation):
    ref_to_native = dict(
        zip(ensemble.reference_atoms, ensemble.node_atoms, strict=True)
    )
    native_paths = tuple(
        tuple(ref_to_native[atom] for atom in path) for path in paths.values()
    )
    (frame,) = ensemble.frames
    if operation == "withhold_origin":
        hidden = native_paths[0][0]
        contacts = tuple(edge for edge in frame.contacts if hidden not in edge)
        observed = tuple(node for node in ensemble.node_atoms if node != hidden)
        return RouteContactFrame(
            frame.structure_index, contacts, frame.weight, observed
        )
    if operation == "sever_first_branch_at_origin":
        severed = {frozenset(native_paths[0][:2])}
    elif operation == "sever_all_branches_at_origin":
        severed = {frozenset(path[:2]) for path in native_paths}
    else:
        raise ValueError(f"unrecognized control operation {operation!r}")
    contacts = tuple(edge for edge in frame.contacts if frozenset(edge) not in severed)
    if len(frame.contacts) - len(contacts) != len(severed):
        raise ValueError("each declared control contact must exist in the parent frame")
    return replace(frame, contacts=contacts)


def _controls(data, spec, criterion):
    source_id = spec["control_source"]
    source = data.ensembles[source_id]
    entries, ensembles, availability = [], {}, {}
    for control in spec["controls"]:
        label = control["id"]
        frame = _control_frame(source, data.paths, control["operation"])
        ensembles[label] = replace(source, frames=(frame,))
        availability[label] = data.candidate.availability[source_id]
        entries.append(
            EnsembleSitePanelReference(
                label,
                "contact controls",
                data.candidate.site_id,
                _objective(label, criterion),
                control["expected"],
                f"analytic modification of contacts on the {source_id} receptor frame",
                control["rationale"],
            )
        )
    return tuple(entries), ensembles, availability


def _record(row, comparison, complete_family):
    label = row.reference.case_id
    patterns = comparison.route_families[complete_family].ensembles[label].patterns
    return {
        "reference": asdict(row.reference),
        "accessibility_only": row.accessibility_only,
        "relay_only": row.relay_only,
        "joint": row.joint,
        "relay_criteria": [
            asdict(criterion) for criterion in row.relay_decision.criteria
        ],
        "joint_criteria": [
            asdict(criterion) for criterion in row.selection.decision.criteria
        ],
        "observed_complete_route_patterns": [asdict(pattern) for pattern in patterns],
    }


def replay(directory, manifest=_MANIFEST, protocol=_PROTOCOL):
    """Keep Abl occupancy fixed and compare the complete routes with one edge."""
    data = _prepare_inputs(directory, manifest)
    raw = protocol.read_bytes()
    spec = json.loads(raw)
    if spec["source_protocol_sha256"] != data.metadata["protocol_sha256"]:
        raise ValueError("the Abl protocol must match the frozen relay panel source")
    entries, ensembles, availability = _controls(
        data, spec, json.loads(manifest.read_bytes())["criterion"]
    )
    complete = data.candidate.route_family
    direct = next(iter(data.paths.values()))[-2:]
    if _RELAY in data.paths or complete == _RELAY:
        raise ValueError(
            "the relay control label must be distinct from complete routes"
        )
    comparison = compare_ensemble_routes(
        data.ensembles | ensembles,
        reference=data.reference,
        routes=data.paths | {_RELAY: direct},
        route_families={
            complete: RouteFamily(tuple(data.paths)),
            _RELAY: RouteFamily((_RELAY,)),
        },
    )
    candidate = replace(
        data.candidate, availability=data.candidate.availability | availability
    )
    observation = EnsembleSitePanelObservation(comparison, candidate)
    references = data.references + entries
    panel = evaluate_ensemble_site_relay_panel(
        references,
        observations={row.case_id: observation for row in references},
        relay_family=_RELAY,
    )
    return {
        "calculation": data.metadata,
        "controls_protocol_sha256": sha256(raw).hexdigest(),
        "control_source": spec["control_source"],
        "controls": spec["controls"],
        "cases": [_record(row, comparison, complete) for row in panel.cases],
        "accessible_summary": _summary(panel.accessible_summary, _METHODS),
        "groups": {
            key: _summary(group, _METHODS) for key, group in panel.groups.items()
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--structures", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = replay(args.structures)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
