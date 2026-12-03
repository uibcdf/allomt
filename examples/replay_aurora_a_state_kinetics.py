"""Replay reported changes in the Aurora A activation-loop kinetics."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

import pyunitwizard as puw

from allomt import (
    StateKineticContext,
    StateKineticEstimate,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    attach_state_kinetics,
    compare_state_kinetics,
    compare_state_populations,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/aurora_a_kinetic_protocol.json"
)


def _values(reading):
    point = reading["value"]
    error = reading["error"]
    return [point, point - error, point + error]


def _provenance(sources, reading):
    return f"{sources[reading['source']]['doi']} | {reading['location']}"


def _populations(context, modulator, sources, readings):
    estimates = []
    for arm, intervention in (("reference", None), ("treated", modulator)):
        reading = readings[arm]
        value, lower, upper = puw.get_value(
            puw.quantity(_values(reading), "percent", standardized=False),
            to_unit="dimensionless",
            value_type=list,
        )
        estimates.append(
            StatePopulation(
                context,
                intervention,
                ThermodynamicQuantity(value, "dimensionless", (lower, upper)),
                _provenance(sources, reading),
            )
        )
    return compare_state_populations(
        context, modulator=modulator, observations=estimates
    )


def _kinetics(states, modulator, sources, readings):
    destination = readings["destination"]
    context = StateKineticContext(
        states[readings["origin"]],
        readings["endpoint"],
        readings["definition"],
        destination=None if destination is None else states[destination],
    )
    estimates = []
    for arm, intervention in (("reference", None), ("treated", modulator)):
        reading = readings[arm]
        value, lower, upper = _values(reading)
        estimates.append(
            StateKineticEstimate(
                context,
                intervention,
                ThermodynamicQuantity(value, readings["unit"], (lower, upper)),
                _provenance(sources, reading),
                derivation=readings.get("derivation"),
            )
        )
    return compare_state_kinetics(context, modulator=modulator, observations=estimates)


def replay(output: Path, protocol_path: Path = _PROTOCOL):
    """Write a new report with the population and matched kinetic comparisons."""
    content = protocol_path.read_bytes()
    protocol = json.loads(content)
    states = {
        state: StatePopulationContext(
            protocol["target"], state, definition, protocol["conditions"]
        )
        for state, definition in protocol["states"].items()
    }
    sources, modulator = protocol["sources"], protocol["modulator"]
    population_input = protocol["population"]
    population = _populations(
        states[population_input["state"]], modulator, sources, population_input
    )
    kinetics = [
        _kinetics(states, modulator, sources, readings)
        for readings in protocol["kinetics"].values()
    ]
    design = assemble_conformational_design_evidence(population)
    evidence = attach_state_kinetics(design, kinetics=kinetics)
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "protocol_sha256": sha256(content).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "sources": sources,
        "uncertainty": protocol["uncertainty"],
        "population_design": asdict(evidence.design),
        "kinetic_evidence": {
            name: asdict(row)
            for name, row in zip(protocol["kinetics"], evidence.kinetics, strict=True)
        },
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
