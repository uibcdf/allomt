"""Recreate the two published Aurora A forecasts and optionally score them."""

import argparse
import json
from dataclasses import asdict
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

from allomt import FunctionalAssay, FunctionalReadout, assess_functional_modulation

_VALIDATION = Path(__file__).resolve().parents[1] / "devguide/validation"
_PROTOCOL = _VALIDATION / "aurora_a_transfer_protocol.json"
_OBSERVATIONS = _VALIDATION / "aurora_a_transfer_observations.json"
_PROTOCOL_SHA256 = "f9ecee90b76e30c3663c6bf841293c7fb5c4a8f076004e6bbc627433349a7d67"
_UNITS = {"ir": "dimensionless", "fret": "angstrom"}


def _decimal(value):
    # Use the printed decimals for strict comparisons at the decision boundaries.
    return Decimal(str(value))


def _readout(record, unit, half_increment, provenance):
    if record.get("unit") != unit:
        raise ValueError(f"expected {unit} for {provenance}")
    point = FunctionalReadout(record["value"], unit, provenance)
    if point.value < 0 or (unit == "dimensionless" and point.value > 1):
        raise ValueError(f"out of range for {provenance}")
    return FunctionalReadout(
        point.value,
        unit,
        provenance,
        (point.value - half_increment, point.value + half_increment),
    )


def _forecast(case, unit):
    """Use only the three printed controls, before loading any fourth label."""
    for key in ("limit", "half_increment", "forecast"):
        if case[key].get("unit") != unit:
            raise ValueError(f"expected {unit} for {key}")
    half = case["half_increment"]["value"]
    a, b, c = (
        _readout(case[key], unit, half, f"{case['credit']} | {key.upper()}")
        for key in ("a", "b", "c")
    )
    predicted = _decimal(c.value) + _decimal(b.value) - _decimal(a.value)
    if predicted != _decimal(case["forecast"]["value"]):
        raise ValueError("calculated prediction differs from the registered forecast")
    return {
        "source": case["doi"],
        "endpoint": case["endpoint"],
        "reserved": case["reserved"],
        "baseline": case["c"],
        "transfer": {"value": float(predicted), "unit": unit},
        "limit": case["limit"],
    }, (a, b, c)


def _score(assay, controls, observation, forecast):
    a, b, c = controls
    # The four-arm contrast gives the residual on the reporter's additive scale.
    contrast = assess_functional_modulation(
        assay,
        basal=a,
        probe_only=b,
        intervention_only=c,
        combined=observation,
        neutral_margin=0,
    )
    observed = _decimal(observation.value)
    baseline = abs(observed - _decimal(forecast["baseline"]["value"]))
    transfer = abs(observed - _decimal(forecast["transfer"]["value"]))
    within_limit = transfer <= _decimal(forecast["limit"]["value"])
    return {
        "observation": asdict(observation),
        "baseline_residual": asdict(contrast.probe_effect_with_intervention),
        "transfer_residual": asdict(contrast.modulation),
        "baseline_absolute_error": {"value": float(baseline), "unit": assay.unit},
        "transfer_absolute_error": {"value": float(transfer), "unit": assay.unit},
        "improves": transfer < baseline,
        "within_limit": within_limit,
        "passes": transfer < baseline and within_limit,
    }


def run(*, score=False, observations_path=_OBSERVATIONS):
    """Recompute both fixed forecasts. Missing observations leave scoring incomplete."""
    content = _PROTOCOL.read_bytes()
    if sha256(content).hexdigest() != _PROTOCOL_SHA256:
        raise ValueError("registered Aurora A protocol has changed")
    protocol = json.loads(content)
    cases = protocol["comparisons"]
    forecasts = {}
    controls = {}
    for key, unit in _UNITS.items():
        forecasts[key], controls[key] = _forecast(cases[key], unit)

    report = {
        "issue": protocol["issue"],
        "target": protocol["target"],
        "decision": protocol["decision"],
        "sensitivity": protocol["sensitivity"],
        "protocol_sha256": _PROTOCOL_SHA256,
        "forecasts": forecasts,
        "scores": {},
        "passes_both": None,
    }
    if not score:
        return report

    data = observations_path.read_bytes()
    observations = json.loads(data)["observations"]
    report["observations_sha256"] = sha256(data).hexdigest()
    scores = report["scores"]
    for key, unit in _UNITS.items():
        case = cases[key]
        record = observations.get(key)
        if record is None:
            scores[key] = None
            continue
        observation = _readout(
            record, unit, case["half_increment"]["value"], record["provenance"]
        )
        assay = FunctionalAssay(
            protocol["target"],
            case["endpoint"],
            "TPX2",
            case["target"],
            f"{case['source']} to {case['target']} | {case['credit']}",
            unit,
        )
        scores[key] = _score(assay, controls[key], observation, forecasts[key])
    if None not in scores.values():
        report["passes_both"] = all(row["passes"] for row in scores.values())
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument("--score", action="store_true", help="Read the reserved labels")
    args = parser.parse_args()
    result = run(score=args.score)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
