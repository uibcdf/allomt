"""Diagnostic contrasts at fixed reference values, independent of any provider."""

from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

import pytest


@pytest.fixture
def controls():
    root = Path(__file__).resolve().parents[1]
    return run_path(str(root / "examples" / "compare_mechanism_controls.py"))


def test_observable_specific_contrasts(controls):
    rows = controls["run"]()
    expected = {
        "M": (1 / 3, 0, 0, 0),
        "P": (0, 0.5, 0, 0),
        "F": (0, 0, 3, 0),
        "K": (0, 0, 0, 12),
        "N": (0, 0, 0, 0),
    }
    assert rows.keys() == expected.keys()
    for case, row in rows.items():
        changes = row["observed_changes"]
        assert changes["mean"] == 0
        assert (
            changes["remote"],
            changes["population_b"],
            changes["variance"],
            changes["relaxation_per_s"],
        ) == expected[case]
        assert row["predicted_change_b"] == expected[case][1]
        assert row["association_ratio"] == (5 / 3 if case == "P" else 1)
    kinetic = rows["K"]["observed_changes"]
    assert (kinetic["forward_per_s"], kinetic["reverse_per_s"]) == (3, 9)
    population = rows["P"]["observed_changes"]
    assert (population["forward_per_s"], population["reverse_per_s"]) == (2, -2)


def test_held_out_observable_cannot_change_forecast(controls):
    controls["OBSERVED"]["P"] = controls["REFERENCE"]
    row = controls["run"]()["P"]
    assert row["observed_changes"]["population_b"] == 0
    assert row["predicted_change_b"] == 0.5
    assert row["association_ratio"] == 5 / 3


def test_consumer_rejects_unassigned_mass_even_if_input_was_renormalized(controls):
    record = SimpleNamespace(populations={"B": 0.25, "A": 0.75}, unassigned_fraction=0)
    assert controls["_complete_fractions"](record) == (0.75, 0.25)
    record.unassigned_fraction = 0.25
    with pytest.raises(ValueError, match="unassigned"):
        controls["_complete_fractions"](record)
