"""Replay seven fixed probe response forecasts and optionally score them."""

import argparse
import json
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path

from allomt import (
    FunctionalAssay,
    FunctionalReadout,
    ProbeResponse,
    ThermodynamicQuantity,
    compare_response_scales,
)

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PROTOCOL = _DATA / "response_transfer_panel_protocol.json"
_OUTCOMES = _DATA / "response_transfer_panel_observations.json"
_PROTOCOL_SHA = "b3e3a51c8001da81d07993be33aabb4f0a3a9f4cd8dd0b2807e2f62ca20bc297"
_OUTCOMES_SHA = "352241ae10053a4ef7c67ae9d710addb464f9aaa93f406b1164f1848135f9b29"


def _pinned(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"changed input: {path.name}")
    return json.loads(data)


def _compare(study, case, observation, *, ranges):
    def read(row, data):
        mean = data["mean"]
        bounds = None
        if ranges:
            lo, hi = mean - data["spread"], mean + data["spread"]
            if study["kind"] == "fraction":
                lo, hi = max(0, lo), min(1, hi)
            bounds = lo, hi
        return FunctionalReadout(mean, study["unit"], f"{study['url']} {row}", bounds)

    a, b, c = (read(row, study["controls"][row]) for row in case["abc"])
    d = None
    if observation is not None:
        if (
            observation["row"] != case["reserved"]
            or observation["unit"] != study["unit"]
        ):
            raise ValueError(f"unexpected row or unit for {case['reserved']}")
        d = read(observation["row"], observation)

    assay = FunctionalAssay(
        study["target"],
        study["endpoint"],
        case["probe"],
        f"{study['source']} to {case['background']}",
        study["conditions"],
        study["unit"],
    )
    source = ProbeResponse(
        assay, study["source"], study["normalization"], study["kind"], a, b
    )
    target = replace(
        source, preparation=case["background"], without_probe=c, with_probe=d
    )
    return compare_response_scales(
        source,
        target,
        tolerance=ThermodynamicQuantity(**study["limit"]),
        error_metric=study["metric"],
    )


def _case(study, case, observation):
    # A zero endpoint in a range can preclude odds even with finite point odds.
    point = _compare(study, case, observation, ranges=False)
    sensitivity = _compare(study, case, observation, ranges=True)
    predictions = {k: v.prediction.value for k, v in point.results.items()}
    if predictions != case["forecast"]:
        raise ValueError(f"forecast changed for {case['reserved']}")

    baseline = point.results["baseline"].error
    scales = {}
    for name, result in point.results.items():
        error = result.error
        bounded = sensitivity.results[name]
        passes = None
        if name != "baseline" and error is not None:
            passes = (
                error.value < baseline.value and error.value <= point.tolerance.value
            )
        scales[name] = {
            "prediction": predictions[name],
            "point_error": error.value if error else None,
            "point_pass": passes,
            "prediction_range": bounded.prediction.bounds
            if bounded.prediction
            else None,
            "error_range": bounded.error.bounds if bounded.error else None,
            "range_status": bounded.status,
        }
    return {
        "assay": asdict(point.source.assay),
        "normalization": point.source.normalization_id,
        "match": asdict(point.match),
        "metric": point.error_metric,
        "limit": study["limit"],
        "spread": study["spread"],
        "observation": observation,
        "scales": scales,
    }


def run(*, score=False):
    """Forecast using only A, B and C. Read the pinned D file only on request."""
    protocol = _pinned(_PROTOCOL, _PROTOCOL_SHA)
    cases = protocol["cases"]
    observations = {}
    if score:
        observations = _pinned(_OUTCOMES, _OUTCOMES_SHA)["observations"]
        if observations.keys() != cases.keys():
            raise ValueError("observations must cover exactly the registered cases")
    return {
        "protocol_sha256": _PROTOCOL_SHA,
        "observations_sha256": _OUTCOMES_SHA if score else None,
        "point_rule": protocol["point_rule"],
        "sensitivity": protocol["sensitivity"],
        "cases": {
            key: _case(protocol["studies"][case["study"]], case, observations.get(key))
            for key, case in cases.items()
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--score", action="store_true", help="Read the reserved outcomes"
    )
    args = parser.parse_args()
    result = run(score=args.score)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
