"""Guard the MBP forecasts that precede the two held-out measurements."""

import json
from math import log, sqrt
from pathlib import Path
from runpy import run_path

import pytest

_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def forecast():
    m = run_path(str(_ROOT / "examples/forecast_mbp_probe.py"))
    return m, m["_load"]("protocol", m["_PLAN"]), m["_load"]("mechanics", m["_MODEL"])


def test_rebuild_frozen_forecast_without_outcome_data(forecast):
    m, plan, data = forecast
    result = m["run"]()
    assert result == json.loads(
        (_ROOT / "devguide/validation/mbp_probe_forecast.json").read_bytes()
    )
    assert result["pair"] == [322, 278] and result["contact_control"] == [295, 211]
    assert result["conditions_mM"] == [0, 3]
    assert [s["panel"] for s in result["samples"].values()] == ["2C", "4D"]
    assert [v["cutoff"] for v in result["forecasts"]] == [12, 14]
    for r, row in zip(result["forecasts"], data["comparisons"], strict=True):
        assert not r["direct"] and r["contact_control_direct"] == [211]
        c = r["nominal"]
        assert c["width_ratio"] == pytest.approx(
            sqrt(row["C"][1]["values"][0] / row["A"][0])
        )
        assert len(r["sensitivities"]) == 5
        for item in [c, *r["sensitivities"]]:
            want = min(
                abs(log(item["width_ratio"] / v)) for v in item["baselines"].values()
            )
            assert want == pytest.approx(item["max_log_gain"])
            assert (want >= log(plan["decision"]["min_gain_factor"])) == item[
                "gain_possible"
            ]


def test_additive_probe_noise_attenuates_the_forecast(forecast):
    m, _, _ = forecast
    ratio = m["_width_ratio"]
    for x in (0.49, 1.44):
        assert ratio(x, 1) == pytest.approx(sqrt(x))
        assert ratio(x, 0.5) == pytest.approx(sqrt((1 + x) / 2))
        assert abs(ratio(x, 0.25) - 1) < abs(ratio(x, 0.5) - 1) < abs(ratio(x, 1) - 1)
    for x, f in ((0, 1), (1, -0.1), (1, 1.01), (float("nan"), 0.5)):
        with pytest.raises(ValueError, match="fraction"):
            ratio(x, f)


def test_ceiling_bounds_the_gain_for_any_positive_measurement(forecast):
    m, _, _ = forecast
    for prediction in (0.55, 0.92, 1.3):
        refs = {"B": 0.85, "I": 0.95, "unchanged": 1}
        ceiling = m["_ceiling"](prediction, refs)

        def gain(target):
            return min(abs(log(v / target)) for v in refs.values()) - abs(
                log(prediction / target)
            )

        assert gain(prediction) == pytest.approx(ceiling)
        assert all(gain(x / 100) <= ceiling + 1.0e-12 for x in range(1, 401))
    assert m["_ceiling"](1, refs) == 0


def test_contacts_and_reused_controls_are_checked(forecast):
    m, plan, data = forecast
    data["contacts"].append(322)
    assert m["_forecast"](plan, data)["forecasts"][0]["direct"] == [322]
    data["matched"]["pairs"][1] = data["matched"]["pairs"][2]
    with pytest.raises(ValueError, match="controls"):
        m["_forecast"](plan, data)


def test_missing_models_incompatible_units_and_broken_pins(forecast):
    m, plan, data = forecast
    with pytest.raises(ValueError, match="unexpected MBP"):
        m["_load"]("mechanics", m["_PLAN"])
    with pytest.raises(ValueError, match="units"):
        m["_forecast"](plan, {**data, "distance_unit": "nm"})
    with pytest.raises(ValueError, match="cutoff"):
        m["_forecast"](plan, {**data, "comparisons": data["comparisons"][:1]})
    data["comparisons"][0]["C"][0]["values"][0] = float("nan")
    with pytest.raises(ValueError, match="variance"):
        m["_forecast"](plan, data)
