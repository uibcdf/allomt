"""Replay published human CaSR variant responses to a PAM and a NAM."""

import argparse
import json
from collections import Counter
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path

from allomt import (
    FunctionalAssay,
    FunctionalReadout,
    ProbeCapacityCheck,
    ResidueIdentity,
    ResidueSubstitution,
    VariantInterventionResponse,
    assess_mutation_sensitivity,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/casr_mutation_sensitivity_protocol.json"
)


def _readout(source, unit, provenance):
    mean, sem = source["mean"], source["sem"]
    bounds = None if sem is None else (mean - sem, mean + sem)
    return FunctionalReadout(mean, unit, provenance, bounds)


def _response(row, study, exposure_id, intervention, *, omit=None):
    construct = row["construct"]
    assay = FunctionalAssay(
        construct,
        study["endpoint"],
        study["probe"],
        intervention,
        study["assay_conditions"],
        study["endpoint_unit"],
    )
    reference = study["reference"]
    substitutions = ()
    if construct != reference:
        mutation = construct.removeprefix("HA-")
        substitutions = (
            ResidueSubstitution(
                ResidueIdentity("", mutation[1:-1], mutation[0]), mutation[-1]
            ),
        )
    origin = f"{study['doi']} | {study['location']} | {construct}"
    return VariantInterventionResponse(
        reference,
        assay,
        _readout(row["probe_only"], assay.unit, f"{origin} | calcium alone"),
        None
        if omit == "with_intervention"
        else _readout(row[exposure_id], assay.unit, f"{origin} | {intervention}"),
        substitutions,
    )


def _case(
    protocol, rows, construct, exposure, *, omit=None, minimum_probe_capacity=None
):
    study = protocol["study"]
    exposure_settings = protocol["exposures"][exposure]
    dose = exposure_settings["concentration"]
    intervention = f"{exposure_settings['modulator']} at {dose['value']} {dose['unit']}"
    reference = _response(rows[study["reference"]], study, exposure, intervention)
    variant = _response(rows[construct], study, exposure, intervention, omit=omit)
    capacity_assay = replace(
        variant.assay, endpoint=study["capacity_endpoint"], unit=study["capacity_unit"]
    )
    capacity = _readout(
        rows[construct]["probe_only_maximum"],
        capacity_assay.unit,
        f"{study['doi']} | {study['location']} | {construct} | calcium-only maximum",
    )
    requirements = dict(protocol["requirements"])
    capacity_minimum = requirements.pop("minimum_probe_capacity")
    if minimum_probe_capacity is not None:
        capacity_minimum = minimum_probe_capacity
    result = assess_mutation_sensitivity(
        reference,
        variant,
        expected_direction=exposure_settings["expected_direction"],
        probe_capacity=ProbeCapacityCheck(capacity_assay, capacity_minimum, capacity),
        **requirements,
    )
    return {"exposure_id": exposure, "exposure": exposure_settings, **asdict(result)}


def run(protocol_path=_PROTOCOL):
    content = protocol_path.read_bytes()
    protocol = json.loads(content)
    rows = {row["construct"]: row for row in protocol["observations"]}
    cases = [
        _case(protocol, rows, construct, exposure)
        for exposure in protocol["exposures"]
        for construct in rows
        if construct != protocol["study"]["reference"]
    ]
    controls = {}
    for control in protocol["controls"]:
        settings = dict(control)
        control_id = settings.pop("id")
        controls[control_id] = _case(protocol, rows, **settings)
    return {
        "protocol_sha256": sha256(content).hexdigest(),
        "study": protocol["study"],
        "status_counts": dict(Counter(case["status"] for case in cases)),
        "cases": cases,
        "controls": controls,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, help="Save the deterministic JSON report."
    )
    output = parser.parse_args().output
    report = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if output is None:
        print(report, end="")
    else:
        output.write_text(report, encoding="utf-8")


if __name__ == "__main__":
    main()
