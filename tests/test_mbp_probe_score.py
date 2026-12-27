"""Check held-out width readings and minimum gain at both MBP network cutoffs."""

from copy import deepcopy
from math import exp, log
from pathlib import Path
from runpy import run_path

import pytest

_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def study():
    m = run_path(str(_ROOT / "examples/score_mbp_probe.py"))
    path = _ROOT / "devguide/validation"
    return (
        m,
        m["_pinned"](path / "mbp_probe_forecast.json", m["_FORECAST"]),
        m["_pinned"](path / "mbp_probe_readings.json", m["_READINGS"]),
    )


def test_widths_use_labelled_ticks_and_the_two_averages(study):
    m, _, _ = study
    result = m["run"]()
    assert result["passes"] is False
    assert result["experimental_confidence"] is None
    assert result["new_protein_tested"] is False
    for label, free, bound in (("Ru", 2.279671, 4.383079), ("Fe", 3.186335, 5.714286)):
        o = result["results"][label]["observation"]
        assert o["widths_angstrom"] == pytest.approx([free, bound])
        assert o["ratio"] == pytest.approx(bound / free)
        assert o["sensitivity"] == pytest.approx(
            [(bound - 0.1) / (free + 0.1), (bound + 0.1) / (free - 0.1)]
        )
        assert o["reading_error_angstrom"] == 0.1


def test_broadening_is_underestimated_even_at_closest_reading(study):
    m, forecast, readings = study
    results = m["_score"](forecast, readings)["results"]
    for item in results.values():
        lo, hi = item["observation"]["sensitivity"]
        for row in item["comparisons"]:
            assert row["passes"] is False
            for v in [row["nominal"], *row["sensitivities"]]:
                p = v["width_ratio"]
                assert 1 < p < lo / 1.1
                assert exp(v["interval"]["max_absolute_log_error"]) == pytest.approx(
                    hi / p
                )
                assert not v["point"]["within_limit"]
                assert not v["interval"]["beats_baselines"]
            gains = row["nominal"]["point"]["minimum_log_gains"]
            assert gains["B"] < 0 < gains["I"] < log(1.02) < gains["unchanged"]


def test_synthetic_selective_response_must_pass_every_condition(study):
    m, forecast, readings = study
    for s in readings["panels"].values():
        y = s["tick_y"]
        s["mean_y"] = [y[-1] - f * (y[-1] - y[0]) for f in (0.5, 0.6)]
    for row in forecast["forecasts"]:
        row["nominal"].update(
            width_ratio=1.2,
            above_median=True,
            max_log_gain=log(1.2),
            baselines={"B": 1, "I": 1, "unchanged": 1},
        )
    assert m["_score"](forecast, readings)["passes"] is True
    forecast["forecasts"][1]["nominal"]["above_median"] = False
    assert m["_score"](forecast, readings)["passes"] is False
    forecast["forecasts"][1]["nominal"]["above_median"] = True
    readings["panels"]["Ru"]["mean_y"][1] = readings["panels"]["Ru"]["mean_y"][0]
    assert m["_score"](forecast, readings)["passes"] is False


def test_point_advantage_can_disappear_over_reading_range(study):
    m, forecast, _ = study
    predict = {
        "width_ratio": 1.2,
        "baselines": {"B": 1.15, "I": 1.13, "unchanged": 1.0},
        "max_log_gain": log(1.2 / 1.15),
        "above_median": True,
    }
    criteria = forecast["decision"]
    assert m["_evaluate"](predict, [1.2], criteria)["passes"]
    result = m["_evaluate"](predict, [1.15, 1.25], criteria)
    assert result["within_limit"] and not result["beats_baselines"]
    assert result["minimum_log_gains"]["B"] < 0
    predict["max_log_gain"] = 0
    with pytest.raises(ValueError, match="bound"):
        m["_evaluate"](predict, [1.2], criteria)


def test_ineligible_or_ambiguous_observation_withholds_aggregate(study):
    m, forecast, readings = study
    forecast["forecasts"][0]["direct"] = [278]
    assert m["_score"](forecast, readings)["passes"] is None
    forecast["forecasts"][0]["direct"] = []
    readings["panels"]["Fe"]["mean_y"] = None
    result = m["_score"](forecast, readings)
    assert result["passes"] is None
    assert result["results"]["Fe"]["comparisons"][1]["passes"] is None


def test_mismatched_panels_units_or_axis_are_rejected(study):
    m, forecast, readings = study
    for key, value in (("unit", "nm"), ("pair", [295, 211]), ("maltose_mM", [3, 0])):
        with pytest.raises(ValueError, match="conditions"):
            m["_score"](forecast, {**readings, key: value})
    for key, value, reason in (
        ("panel", "4D", "series"),
        ("n", [14, 13], "series"),
        ("mean_y", [4300, 4700], "width"),
        ("tick_y", [3355, 3611, 3900, 4121, 4377, 4632], "tick"),
    ):
        other = deepcopy(readings)
        other["panels"]["Ru"][key] = value
        with pytest.raises(ValueError, match=reason):
            m["_score"](forecast, other)


def test_only_the_committed_forecast_is_accepted(study, tmp_path):
    m, _, _ = study
    path = tmp_path / "other.json"
    path.write_text("{}")
    with pytest.raises(ValueError, match="unexpected other"):
        m["run"](forecast=path)


def test_marker_requires_a_contiguous_dark_run_and_the_pinned_article(study, tmp_path):
    _, _, readings = study
    m = run_path(str(_ROOT / "examples/_mbp_probe_panels.py"))
    black = bytes(15)
    white = bytes([255]) * 15
    red = bytes([255, 0, 0]) * 5
    assert m["_centres"](red + black + black + white, 5, (0, 4), (0, 5), 80, 5) == [1.5]
    assert (
        m["_centres"](black[:6] + red[6:9] + black[9:], 5, (0, 1), (0, 5), 80, 4) == []
    )
    path = tmp_path / "other.pdf"
    path.write_bytes(b"other")
    with pytest.raises(ValueError, match="PDF"):
        m["verify"](path, readings)
