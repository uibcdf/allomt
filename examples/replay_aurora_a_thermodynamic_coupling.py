"""Compare both binding paths from published Aurora A affinity measurements."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from math import isfinite, log10
from pathlib import Path

import pyunitwizard as puw

from allomt import (
    BindingCycleContext,
    ConditionalBinding,
    ThermodynamicQuantity,
    assess_thermodynamic_coupling,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/aurora_a_thermodynamic_protocol.json"
)


def _read_affinity(record, reading_allowance):
    (low_y, low_kd), (high_y, high_kd) = record["axis_ticks"]
    top_y, bottom_y = record["whisker_y"]
    bar_y = record["bar_y"]
    if not (high_y < low_y and 0 < low_kd < high_kd and top_y <= bar_y <= bottom_y):
        raise ValueError(
            "expected an increasing Kd scale up the axis and ordered whiskers"
        )

    log_low = log10(low_kd)
    pixel_scale = (log10(high_kd) - log_low) / (high_y - low_y)
    value, lower, upper = (
        10 ** (log_low + pixel_scale * (row - low_y))
        for row in (bar_y, bottom_y + reading_allowance, top_y - reading_allowance)
    )
    return ThermodynamicQuantity(value, record["unit"], (lower, upper))


def replay(output: Path, protocol_path: Path = _PROTOCOL):
    """Reproduce the digitized affinities and write a new cycle report."""
    content = protocol_path.read_bytes()
    protocol = json.loads(content)
    reference = protocol["temperature"]
    temperature = puw.get_value(
        puw.quantity(reference["value"], reference["unit"], standardized=False),
        to_unit="K",
        value_type=float,
    )
    context = BindingCycleContext(
        protocol["target"],
        protocol["conditions"],
        ThermodynamicQuantity(temperature, "K"),
        protocol["standard_state"],
    )
    source = protocol["source"]
    digitization = protocol["digitization"]
    reading_allowance = digitization["whisker_reading_allowance_pixels"]
    if not isfinite(reading_allowance) or reading_allowance < 0:
        raise ValueError("the pixel reading allowance must be finite and nonnegative")

    source_affinities = []
    observations = []
    for record in protocol["affinities"]:
        affinity = _read_affinity(record, reading_allowance)
        value, lower, upper = puw.get_value(
            puw.quantity(
                [affinity.value, *affinity.bounds], affinity.unit, standardized=False
            ),
            to_unit="mol/L",
            value_type=list,
        )
        provenance = (
            f"{source['figure_doi']} | {record['panel']} | {digitization['series']}"
        )
        observations.append(
            ConditionalBinding(
                context,
                record["ligand"],
                record["occupied_by"],
                "dissociation_constant",
                ThermodynamicQuantity(value, "mol/L", (lower, upper)),
                provenance,
            )
        )
        source_affinities.append({**record, "digitized_kd": asdict(affinity)})

    cycle = assess_thermodynamic_coupling(
        context,
        probe=protocol["probe"],
        modulator=protocol["modulator"],
        observations=observations,
    )
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "protocol_sha256": sha256(content).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "source": source,
        "temperature_reference": reference,
        "digitization": digitization,
        "source_affinities": source_affinities,
        "cycle": asdict(cycle),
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
