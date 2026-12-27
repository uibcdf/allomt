"""Guard the distinction between MBP label mobility and backbone motion."""

from math import inf, sqrt
from pathlib import Path
from runpy import run_path

import pytest

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture
def study(monkeypatch):
    monkeypatch.syspath_prepend(str(_EXAMPLES))
    return run_path(str(_EXAMPLES / "replay_mbp_labels.py"))


@pytest.fixture
def inputs(study):
    def read(kind, key):
        return study["_pinned"](study["_DATA"] / f"mbp_labels_{kind}.json", study[key])

    return read("moments", "_MOMENTS"), read("protocol", "_PROTOCOL")


def test_same_angles_differ_from_state_specific_filtering(study):
    report = study["run"]()
    assert not report["independent_validation"]
    assert report["pair"] == [322, 278]
    row = report["settings"]["primary"]
    assert row["free"]["counts"] == [1072, 845]
    assert row["bound"]["counts"] == [1269, 695]
    assert row["common_counts"] == [1072, 576]
    assert row["common"]["width_ratio"] == pytest.approx(0.867459)
    assert row["common"]["mean_shift"] == pytest.approx(5.379091)
    effect = row["state_specific"]
    assert effect["width_ratio"] == pytest.approx(0.935671)
    assert effect["mean_shift"] == pytest.approx(4.790596)
    assert effect["smoothed_ratio"] == pytest.approx(
        sqrt((2.86654331**2 + 1) / (3.06362345**2 + 1))
    )
    donor, metal = effect["conditional_variance_changes"]
    assert donor == pytest.approx(0.724735)
    assert metal == pytest.approx(-1.892034)
    # Interaction of the two orientations leaves a small residual.
    assert -0.002 < effect["variance_change"] - donor - metal < 0


def test_measured_shift_is_separate_from_width(study):
    obs = study["run"]()["observations"]
    for label, shift, ratio in (("Ru", 6.461087, 1.922680), ("Fe", 5.898058, 1.793372)):
        assert obs[label]["shift"] == pytest.approx(shift)
        assert obs[label]["shift_sensitivity"] == pytest.approx(
            [shift - 0.2, shift + 0.2]
        )
        assert obs[label]["ratio"] == pytest.approx(ratio)


def test_sensitivity_includes_reversal_and_excludes_sugar_blocking(study):
    report = study["run"]()
    rows = report["settings"]
    assert len(rows) == 10
    assert rows["straighter"]["state_specific"]["width_ratio"] > 1
    assert rows["fine"]["state_specific"]["width_ratio"] == pytest.approx(0.930175)
    for row in rows.values():
        assert row["sugar_exclusions"] == [0, 0]
        assert row["state_specific"]["mean_shift"] < 5.69
        assert row["common"]["width_ratio"] < row["state_specific"]["width_ratio"]
        assert len(row["mixtures"]) == 12
        for check in row["mixtures"]:
            assert not check["intersects_readings"]
            assert not check["within_factor_somewhere"]
            low = report["observations"][check["chelate"]]["sensitivity"][0]
            assert check["range"][1] < low / report["error_factor"]


def test_mixture_uses_variances_and_can_reach_an_interior_target(study):
    envelope = study["_envelope"]
    for a, b in ((1, 2), (2, 1)):
        m = envelope(a, b, [1.3, 1.7], 1.1)
        assert m["half_ratio"] == pytest.approx(sqrt(2.5))
        assert m["range"] == [1, 2]
        assert m["intersects_readings"]
        near = envelope(a, b, [2.1, 2.3], 1.1)
        assert not near["intersects_readings"]
        assert near["within_factor_somewhere"]
    for bad in (0, inf, float("nan")):
        with pytest.raises(ValueError, match="variance mixture"):
            envelope(bad, 1, [1, 2], 1.1)


def test_reject_wrong_units_and_impossible_screening(inputs, study):
    data, plan = inputs
    validate = study["_validate"]
    for key, value in [
        ("length_unit", "nm"),
        ("variance_unit", "angstrom"),
        ("pair", [278, 322]),
    ]:
        with pytest.raises(ValueError, match="positions or units"):
            validate(data | {key: value}, plan)
    for key, value in [("cb_separation", [1, 2]), ("screening_radii", [9, 15])]:
        with pytest.raises(ValueError, match="overlap|radius"):
            validate(data | {key: value}, plan)
    rows = data["settings"]["primary"]
    rows["C"]["counts"][0] -= 1
    with pytest.raises(ValueError, match="sugar reach"):
        validate(data, plan)


def test_reject_impossible_variances_and_common_counts(inputs, study):
    data, plan = inputs
    rows = data["settings"]["primary"]
    rows["common_C"]["counts"][1] += 1
    with pytest.raises(ValueError, match="overlap"):
        study["_validate"](data, plan)
    rows["common_C"]["counts"][1] -= 1
    rows["A"]["conditional_mean_variances"] = [6, 6]
    with pytest.raises(ValueError, match="moments"):
        study["_validate"](data, plan)


def test_check_every_distance_tick_and_cross(inputs, study):
    _, plan = inputs
    panel = plan["x_pixels"]["Ru"]
    with pytest.raises(ValueError, match="mean position"):
        study["_means"](panel | {"mean_x": [0, 3059]})
    panel["tick_x"][-1] -= 3
    with pytest.raises(ValueError, match="calibration"):
        study["_means"](panel)


def test_vertical_arm_requires_aligned_dark_pixels():
    centres = run_path(str(_EXAMPLES / "_mbp_probe_panels.py"))["_centres"]
    black, red, white = bytes(3), bytes([255, 0, 0]), bytes([255] * 3)
    line = white + black + black + red + white
    assert centres(line * 7, 5, (1, 6), (0, 5), 80, 5, vertical=True) == [1.5]
    middle = white + red + red + red + white
    assert (
        centres(line * 3 + middle + line * 3, 5, (1, 6), (0, 5), 80, 5, vertical=True)
        == []
    )
