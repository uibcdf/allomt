"""Replay the published M4 dose pairs with simultaneous cell-mean intervals."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from itertools import product
from math import isfinite
from pathlib import Path

import scipy
from scipy.stats import t

import allomt
from allomt import (
    FunctionalAssay,
    FunctionalDoseReadout,
    FunctionalReadout,
    assess_functional_dose_profile,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/m4_functional_dose_protocol.json"
)


def _bounded_observations(protocol, assay):
    source = protocol["source"]
    observations = protocol["observations"]
    confidence = protocol["uncertainty"]["family_confidence"]
    if not observations or not 0 < confidence < 1:
        raise ValueError(
            "the interval family needs observations and a confidence in (0, 1)"
        )
    tail = (1 - confidence) / (2 * len(observations))

    for row in observations:
        mean, sem, n = row["mean"], row["sem"], row["n"]
        if type(n) is not int or n < 2 or not isfinite(sem) or sem < 0:
            raise ValueError(
                "a cell needs finite nonnegative SEM and at least two experiments"
            )
        half_width = float(t.isf(tail, n - 1)) * sem
        cells = ", ".join(row["cells"])
        readout = FunctionalReadout(
            mean,
            assay.unit,
            f"{source['workbook']} | {source['sheet']} | {cells} (mean, SEM, N)",
            (mean - half_width, mean + half_width),
        )
        yield FunctionalDoseReadout(*row["dose_pair"], readout)


def _summary(point):
    result = point.result
    return {
        "dose_pair": [point.probe_concentration, point.intervention_concentration],
        "modulation": asdict(result.modulation)
        if result.modulation is not None
        else None,
        "probe_effect": asdict(result.probe_effect)
        if result.probe_effect is not None
        else None,
        "direction": result.direction,
        "missing_conditions": point.missing_conditions,
    }


def main(output: Path, protocol_path: Path = _PROTOCOL):
    protocol_bytes = protocol_path.read_bytes()
    protocol = json.loads(protocol_bytes)
    assay = FunctionalAssay(**protocol["assay"])
    settings = {
        "concentration_unit": protocol["concentration_unit"],
        "neutral_margin": protocol["neutral_margin"],
        "dose_pairs": tuple(
            product(
                protocol["probe_concentrations"],
                protocol["intervention_concentrations"],
            )
        ),
    }
    observations = tuple(_bounded_observations(protocol, assay))
    profile = assess_functional_dose_profile(
        assay, observations=observations, **settings
    )
    removed_control = tuple(protocol["removed_control"])
    missing_control = assess_functional_dose_profile(
        assay,
        observations=(
            observation
            for observation in observations
            if (observation.probe_concentration, observation.intervention_concentration)
            != removed_control
        ),
        **settings,
    )
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "protocol_sha256": sha256(protocol_bytes).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "source": protocol["source"],
        "assay": asdict(profile.assay),
        "concentration_unit": profile.concentration_unit,
        "neutral_margin": protocol["neutral_margin"],
        "uncertainty": {
            **protocol["uncertainty"],
            "observed_cell_count": len(observations),
        },
        "comparisons": [_summary(point) for point in profile.comparisons],
        "missing_control": {
            "removed_dose_pair": removed_control,
            "affected": [
                _summary(incomplete)
                for full, incomplete in zip(
                    profile.comparisons, missing_control.comparisons, strict=True
                )
                if full != incomplete
            ],
        },
        "python": platform.python_version(),
        "runtime": {
            module.__name__: {
                "version": version(module.__name__),
                "origin": str(Path(module.__file__).resolve()),
            }
            for module in (allomt, scipy)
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
    main(args.output, args.protocol)
