"""Replay conditional M4 binding from the reported equilibrium fit."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from math import isfinite
from pathlib import Path

import pyunitwizard as puw
from scipy.stats import t

from allomt import (
    BindingCycleContext,
    ConditionalBinding,
    ThermodynamicQuantity,
    assess_thermodynamic_coupling,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/m4_thermodynamic_protocol.json"
)


def _parameter_bounds(parameter, tail):
    mean, sem, n = (parameter[key] for key in ("mean", "sem", "n"))
    if type(n) is not int or n < 2 or not isfinite(sem) or sem < 0:
        raise ValueError(
            "a fitted parameter needs a finite SEM and at least two experiments"
        )
    half_width = float(t.isf(tail, n - 1)) * sem
    return mean - half_width, mean + half_width


def _dissociation_constant(pk, lower, upper):
    # Dissociation constants decrease as the negative logarithm increases.
    return ThermodynamicQuantity(10**-pk, "mol/L", (10**-upper, 10**-lower))


def _probe_result(protocol, context, probe, fit, tail):
    pk, alpha = (fit[key]["mean"] for key in ("pKi", "log10_alpha"))
    pk_lower, pk_upper = _parameter_bounds(fit["pKi"], tail)
    alpha_lower, alpha_upper = _parameter_bounds(fit["log10_alpha"], tail)
    modulator = protocol["modulator"]
    source = protocol["source"]
    provenance = f"{source['doi']} | {source['location']} | {probe}"
    observation = (
        ConditionalBinding(
            context,
            probe,
            None,
            "dissociation_constant",
            _dissociation_constant(pk, pk_lower, pk_upper),
            f"{provenance} | unoccupied pKi",
        ),
        ConditionalBinding(
            context,
            probe,
            modulator,
            "dissociation_constant",
            _dissociation_constant(
                pk + alpha, pk_lower + alpha_lower, pk_upper + alpha_upper
            ),
            f"{provenance} | occupied pKi derived as unoccupied pKi + log10(alpha)",
        ),
    )
    result = assess_thermodynamic_coupling(
        context, probe=probe, modulator=modulator, observations=observation
    )
    return {
        "source_fit": fit,
        "alpha": asdict(
            ThermodynamicQuantity(
                10**alpha, "dimensionless", (10**alpha_lower, 10**alpha_upper)
            )
        ),
        "cycle": asdict(result),
    }


def replay(output: Path, protocol_path: Path = _PROTOCOL):
    """Write the probe comparisons and their evidence to a new report."""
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
    probes = protocol["probes"]
    confidence = protocol["uncertainty"]["family_confidence"]
    if not probes or not 0 < confidence < 1:
        raise ValueError("the interval family needs probes and a confidence in (0, 1)")
    parameter_count = 2 * len(probes)
    tail = (1 - confidence) / (2 * parameter_count)
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "protocol_sha256": sha256(content).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "source": protocol["source"],
        "temperature_reference": reference,
        "uncertainty": {**protocol["uncertainty"], "parameter_count": parameter_count},
        "probes": {
            probe: _probe_result(protocol, context, probe, fit, tail)
            for probe, fit in probes.items()
        },
        "python": platform.python_version(),
        "runtime": {
            name: version(name) for name in ("allomt", "pyunitwizard", "scipy")
        },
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
