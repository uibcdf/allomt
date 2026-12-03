"""Replay the published Aurora A population shifts and their design context."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

import pyunitwizard as puw

from allomt import (
    BindingCycleContext,
    ConditionalBinding,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    assess_thermodynamic_coupling,
    compare_state_populations,
)

_VALIDATION = Path(__file__).resolve().parents[1] / "devguide/validation"
_PROTOCOL = _VALIDATION / "aurora_a_population_protocol.json"
_AFFINITY_RECEIPT = _VALIDATION / "aurora_a_thermodynamic_execution.json"


def _quantity(value, bounds, unit, target_unit):
    value, lower, upper = puw.get_value(
        puw.quantity([value, *bounds], unit, standardized=False),
        to_unit=target_unit,
        value_type=list,
    )
    return ThermodynamicQuantity(value, target_unit, (lower, upper))


def _population(context, ligand, reading, provenance):
    point = reading["percent"]
    error = reading["fitting_error_percent"]
    estimate = _quantity(
        point, (point - error, point + error), "percent", "dimensionless"
    )
    return StatePopulation(context, ligand, estimate, provenance)


def _compare_state(protocol, state, entries):
    context = StatePopulationContext(
        protocol["target"],
        state,
        entries["definition"],
        protocol["conditions"],
        probe=protocol["probe"],
    )
    modulator = protocol["modulator"]
    source = protocol["source"]
    provenance = f"{source['doi']} | Table 1 | {state}"
    return compare_state_populations(
        context,
        modulator=modulator,
        observations=(
            _population(context, None, entries["apo"], f"{provenance} | apo"),
            _population(
                context, modulator, entries["tpx2"], f"{provenance} | {modulator}"
            ),
        ),
        neutral_margin=protocol["neutral_margin"],
    )


def _binding_cycle(receipt):
    context = BindingCycleContext(
        **{
            **receipt["context"],
            "temperature": ThermodynamicQuantity(**receipt["context"]["temperature"]),
        }
    )
    provenance = (
        f"{receipt['source']['figure_doi']} | {receipt['digitization']['series']}"
    )
    observations = []
    for entry in receipt["digitized_affinities"]:
        point = entry["digitized_kd"]
        observations.append(
            ConditionalBinding(
                context,
                entry["ligand"],
                entry["occupied_by"],
                "dissociation_constant",
                _quantity(point["value"], point["bounds"], point["unit"], "mol/L"),
                f"{provenance} | {entry['panel']}",
            )
        )
    return assess_thermodynamic_coupling(
        context,
        probe=receipt["cycle"]["probe_path"]["ligand"],
        modulator=receipt["cycle"]["modulator_path"]["ligand"],
        observations=observations,
    )


def replay(output: Path, protocol_path: Path = _PROTOCOL):
    """Write a new report with each population and its companion evidence."""
    content = protocol_path.read_bytes()
    protocol = json.loads(content)
    affinity_content = _AFFINITY_RECEIPT.read_bytes()
    affinity = _binding_cycle(json.loads(affinity_content))
    shifts = {
        state: _compare_state(protocol, state, entries)
        for state, entries in protocol["states"].items()
    }
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "protocol_sha256": sha256(content).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "source": protocol["source"],
        "uncertainty": protocol["uncertainty"],
        "reference_affinity_receipt_sha256": sha256(affinity_content).hexdigest(),
        "design_evidence": asdict(
            assemble_conformational_design_evidence(
                shifts[protocol["design_state"]], affinity=affinity
            )
        ),
        "population_shifts": {state: asdict(shift) for state, shift in shifts.items()},
        "python": platform.python_version(),
        "runtime": {name: version(name) for name in ("allomt", "pyunitwizard")},
    }
    with output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output", type=Path, help="path for the new JSON evidence report"
    )
    parser.add_argument("--protocol", type=Path, default=_PROTOCOL)
    args = parser.parse_args()
    replay(args.output, args.protocol)
