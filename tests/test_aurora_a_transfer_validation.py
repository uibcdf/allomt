import json
from itertools import product
from pathlib import Path
from runpy import run_path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_REPLAY = run_path(str(_ROOT / "examples/replay_aurora_a_transfer_validation.py"))
_RUN = _REPLAY["run"]


@pytest.mark.parametrize(
    "key,unit,scale,labels,limit",
    [
        ("ir", "dimensionless", 100, (25, 59, 40, 85), 5),
        ("fret", "angstrom", 1, (32, 50, 34, 54), 1),
    ],
)
def test_forecasts_and_rounding_against_printed_labels(key, unit, scale, labels, limit):
    # Work in the original integer labels, independently of the JSON arithmetic.
    a, b, c, d = labels
    report = _RUN(score=True)
    forecast = report["forecasts"][key]
    assert forecast["baseline"] == {"value": c / scale, "unit": unit}
    assert forecast["transfer"] == {"value": (c + b - a) / scale, "unit": unit}
    assert forecast["limit"] == {"value": limit / scale, "unit": unit}
    score = report["scores"][key]
    assert score["observation"]["value"] == d / scale
    assert score["observation"]["unit"] == unit
    assert forecast["source"] in score["observation"]["provenance"]
    for method, shift in (("baseline", 0), ("transfer", b - a)):
        errors = []
        for da, db, dc, dd in product((-0.5, 0.5), repeat=4):
            prediction = c + dc
            if method == "transfer":
                prediction += (b + db) - (a + da)
            errors.append((d + dd - prediction) / scale)
        residual = score[f"{method}_residual"]
        assert residual["unit"] == unit
        assert residual["value"] == pytest.approx((d - c - shift) / scale)
        assert residual["bounds"] == pytest.approx((min(errors), max(errors)))
        assert score[f"{method}_absolute_error"] == {
            "value": abs(d - c - shift) / scale,
            "unit": unit,
        }
    assert score["improves"] is True
    assert score["within_limit"] is False
    assert score["passes"] is False
    assert report["passes_both"] is False


def test_forecasts_do_not_open_the_reserved_file(tmp_path):
    withheld = _RUN(observations_path=tmp_path / "does-not-exist.json")
    assert withheld["forecasts"] == _RUN(score=True)["forecasts"]
    assert withheld["scores"] == {}
    assert withheld["passes_both"] is None
    assert "observations_sha256" not in withheld


@pytest.fixture
def score_with(tmp_path):
    def score(observations):
        path = tmp_path / "observations.json"
        path.write_text(json.dumps({"observations": observations}), encoding="utf-8")
        return _RUN(score=True, observations_path=path)

    return score


@pytest.mark.parametrize(
    "ir,fret,ir_pass,fret_pass",
    [
        (0.79, 51, True, True),
        (0.69, 53, True, True),
        (0.80, 52, False, True),
        (0.74, 50, True, False),
    ],
)
def test_both_limits_are_inclusive_and_both_required(
    score_with, ir, fret, ir_pass, fret_pass
):
    rows = json.loads(_REPLAY["_OBSERVATIONS"].read_bytes())["observations"]
    rows["ir"]["value"] = ir
    rows["fret"]["value"] = fret
    report = score_with(rows)
    assert report["forecasts"] == _RUN()["forecasts"]
    assert report["scores"]["ir"]["passes"] is ir_pass
    assert report["scores"]["fret"]["passes"] is fret_pass
    assert report["passes_both"] is (ir_pass and fret_pass)


def test_equal_error_fails_even_inside_tolerance():
    # Synthetic two-angstrom shift with the observation exactly halfway.
    case = json.loads(_REPLAY["_PROTOCOL"].read_bytes())["comparisons"]["fret"]
    case["b"]["value"] = 34
    case["forecast"]["value"] = 36
    forecast, controls = _REPLAY["_forecast"](case, "angstrom")
    assay = _REPLAY["FunctionalAssay"](
        "target", "distance", "probe", "state", "test", "angstrom"
    )
    observation = _REPLAY["FunctionalReadout"](35, "angstrom", "synthetic")
    score = _REPLAY["_score"](assay, controls, observation, forecast)
    assert score["within_limit"] is True
    assert score["improves"] is False
    assert score["passes"] is False


def test_missing_observation_keeps_both_forecasts_and_prevents_joint_pass(score_with):
    report = score_with(
        {"ir": {"value": 0.74, "unit": "dimensionless", "provenance": "test"}}
    )
    assert report["forecasts"] == _RUN()["forecasts"]
    assert report["scores"]["ir"]["passes"] is True
    assert report["scores"]["fret"] is None
    assert report["passes_both"] is None


@pytest.mark.parametrize(
    "key,value,unit",
    [
        ("ir", 0.85, "percent"),
        ("ir", 85, "dimensionless"),
        ("fret", 54, "nanometer"),
        ("fret", -1, "angstrom"),
        ("fret", 54, None),
    ],
)
def test_invalid_observations_are_rejected(score_with, key, value, unit):
    with pytest.raises(ValueError, match="expected|out of range"):
        score_with({key: {"value": value, "unit": unit, "provenance": "test"}})
