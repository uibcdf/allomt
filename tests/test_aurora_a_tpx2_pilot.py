import json
from pathlib import Path
from runpy import run_path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_PILOT = run_path(str(_ROOT / "examples/replay_aurora_a_tpx2_pilot.py"))


def _check_fraction(record, value, low, high):
    assert record["unit"] == "dimensionless"
    assert record["value"] == pytest.approx(value)
    assert record["bounds"] == pytest.approx((low, high))


def test_pilot_compares_both_predictions_against_the_fourth_fit():
    report = _PILOT["run"]()
    assert report["primary"] == "active loop"
    active = report["states"]["active loop"]
    _check_fraction(active["unphosphorylated"]["change"], 0.10, 0.04, 0.16)
    _check_fraction(active["phosphorylated"]["treated"]["estimate"], 0.86, 0.84, 0.88)
    _check_fraction(active["apo_only"]["prediction"], 0.77, 0.76, 0.78)
    _check_fraction(active["apo_only"]["observed_minus_predicted"], 0.09, 0.06, 0.12)
    assert active["apo_only"]["residual_direction"] == "increased"
    _check_fraction(active["transfer"]["prediction"], 0.87, 0.80, 0.94)
    _check_fraction(active["transfer"]["observed_minus_predicted"], -0.01, -0.10, 0.08)
    assert active["transfer"]["residual_direction"] == "unresolved"

    # Preserve the two reported fits even when their sum differs from unity.
    inactive = report["states"]["inactive loop"]
    _check_fraction(inactive["unphosphorylated"]["change"], -0.06, -0.09, -0.03)
    _check_fraction(inactive["transfer"]["prediction"], 0.17, 0.13, 0.21)
    _check_fraction(
        inactive["transfer"]["observed_minus_predicted"], -0.03, -0.09, 0.03
    )
    assert inactive["apo_only"]["residual_direction"] == "decreased"
    assert inactive["transfer"]["residual_direction"] == "unresolved"


def test_masking_the_fourth_fit_keeps_predictions_and_removes_verdicts():
    scored = _PILOT["run"]()
    masked = _PILOT["run"](withhold=True)
    for state, row in masked["states"].items():
        assert row["phosphorylated"]["treated"] is None
        for method in ("apo_only", "transfer"):
            assert (
                row[method]["prediction"]
                == scored["states"][state][method]["prediction"]
            )
            assert row[method]["observed_minus_predicted"] is None
            assert row[method]["residual_direction"] == "missing_conditions"


def test_comparison_value_cannot_change_forecast_and_requires_fraction_units():
    protocol = json.loads(_PILOT["_PROTOCOL"].read_bytes())
    state = "active loop"
    source = json.loads(_PILOT["_BASELINE"].read_bytes())["population_shifts"][state]
    comparison = protocol["phosphorylated"][state]["tpx2"]
    comparison.update(value=0.70, bounds=[0.69, 0.71])
    changed = _PILOT["_compare"](protocol, state, source, withhold=False)
    _check_fraction(changed["transfer"]["prediction"], 0.87, 0.80, 0.94)
    assert changed["transfer"]["residual_direction"] == "decreased"
    comparison["unit"] = "percent"
    with pytest.raises(ValueError, match="dimensionless fraction"):
        _PILOT["_compare"](protocol, state, source, withhold=False)
