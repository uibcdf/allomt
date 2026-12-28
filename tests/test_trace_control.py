"""Check the paired comparison of two internal reinforcement budgets."""

from math import sqrt
from pathlib import Path
from runpy import run_path

import pytest

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture
def study(monkeypatch):
    monkeypatch.syspath_prepend(str(_EXAMPLES))
    return run_path(str(_EXAMPLES / "compare_trace_control.py"))


def test_primary_reporters_and_control_counts(study):
    result = study["run"]()
    assert not result["experimental_values_used"]
    h, s = result["systems"]["HiSiaP"], result["systems"]["SBD2"]
    assert (h["primary"], s["primary"]) == ("306.A", "484.A")
    for system, pair, index, expected in (
        (h, [58, 134], 0, [(0.16719, 0), (0.15685, 0)]),
        (s, [319, 392], 0, [(0.09398, 8), (0.07949, 10)]),
        (s, [369, 451], 1, [(0.11610, 3), (0.11169, 4)]),
    ):
        for cutoff, (gap, smaller) in zip((12, 14), expected, strict=True):
            sample = system["maps"][f"{system['primary']}.{cutoff}"]["panels"][index]
            assert sample["positions"] == pair
            assert sample["reporter"]["T"]["gap_over_B"] == pytest.approx(gap, abs=1e-5)
            assert sample["control_gaps"] == {
                "smaller": smaller,
                "tie": 0,
                "larger": 10 - smaller,
            }


def test_size_and_direction_terms_include_zero_and_opposite_changes(study):
    paired = study["_paired"]
    same = paired([2, 2, 1, 1], [1, 0], [1, 2, 2])
    assert same["I"]["size_squared"] == 0.25
    assert same["I"]["direction_squared"] == 0
    assert same["I"]["width_ceiling"] == sqrt(2)
    assert same["T"]["width_ceiling"] == 1
    assert same["T"]["gap_over_B"] == 0
    assert same["T_minus_I"]["gap_over_B"] == -0.5
    reverse = paired([2, 1, 1, sqrt(2)], [1, 2])
    assert reverse["I"]["cosine"] == pytest.approx(0)
    assert reverse["T"]["cosine"] == -1
    assert reverse["T"]["size_squared"] == 0
    assert reverse["T"]["direction_squared"] == 1
    zero = paired([2, 1, 1, 1], [0, 1])
    assert zero["T"]["cosine"] is zero["T_minus_I"]["cosine"] is None
    assert zero["T"]["size_squared"] == 0.25
    assert zero["T"]["direction_squared"] == 0
    with pytest.raises(ValueError, match="difference norms"):
        paired([2, 1, 1, 1], [1, 3])


def test_reporter_and_whole_receptor_comparisons_remain_separate(study):
    systems = study["run"]()["systems"]
    assert [len(systems[name]["maps"]) for name in ("HiSiaP", "SBD2")] == [4, 8]
    loads = 0
    for name, system in systems.items():
        for key, row in system["maps"].items():
            larger = name == "HiSiaP" and key.endswith(".12")
            assert row["operator_gap"] == ("larger" if larger else "smaller")
            for panel in row["panels"]:
                loads += 1 + sum(panel["control_gaps"].values())
                smaller = panel["positions"] == [319, 392]
                assert panel["gap"] == ("smaller" if smaller else "larger")
                scores = panel["reporter"]
                assert scores["T"]["width_ceiling"] < 1.02
                assert scores["T_minus_I"]["size_squared"] > 0
                assert scores["T_minus_I"]["direction_squared"] < 0
                assert abs(scores["T_minus_I"]["cosine"]) < 0.003
    assert loads == 220


def test_control_medians_follow_the_load_pairing(study):
    # The median gap falls, even though most individual control gaps grow.
    scores = [
        study["_paired"]([1, 1, 1, old], [1, new])
        for old, new in [(1, 1 + 1e-9), (0.1, 0.3), (1, 1.3), (1.1, 0.4)]
    ]
    result = study["_panel"]([[1, 2], [3, 4], [5, 6], [8, 7]], scores, 1e-8)
    assert result["gap"] == "tie"
    assert result["control_gaps"] == {"smaller": 1, "tie": 0, "larger": 2}
    medians = result["control_median"]
    assert medians["T"]["gap_over_B"] < medians["I"]["gap_over_B"]
    assert medians["T_minus_I"]["gap_over_B"] == pytest.approx(0.2)
    assert study["_gap_comparison"](-1e-8, 1e-8) == "tie"


def test_stiffness_increment_is_shared_by_both_endpoints(study):
    plan, previous, baseline, record = study["_inputs"]()
    report = study["_report"](plan, previous, baseline, record)
    for name, system in report["systems"].items():
        for key, row in system["maps"].items():
            t = baseline["systems"][name][key]["added_trace"]
            m = row["internal_edges"]
            assert 2 * m * row["T_increment_per_edge"] == pytest.approx(t, abs=1e-8)
            assert (
                0.47 < row["T_increment_per_edge"] / row["I_increment_per_edge"] < 0.481
            )
            # Verify the cosine relation without relying on the stored squared terms.
            for case in [row["operator"], *(p["reporter"] for p in row["panels"])]:
                for model in ("I", "T"):
                    scores = case[model]
                    a = scores["control_change_over_B"]
                    c = case["C_change_over_B"]
                    turn = 2 * a * c * (1 - scores["cosine"])
                    assert scores["direction_squared"] == pytest.approx(turn)
                    assert scores["gap_over_B"] ** 2 == pytest.approx(
                        (a - c) ** 2 + turn
                    )


def test_reject_wrong_units_maps_and_pairs(study):
    plan, previous, baseline, record = study["_inputs"]()
    report = study["_report"]
    for change in ({"unit": "angstrom"}, {"distance_unit": "nanometer"}):
        with pytest.raises(ValueError, match="units"):
            report(plan, previous, baseline, dict(record, **change))
    with pytest.raises(ValueError, match="system"):
        report(plan, previous, baseline, dict(record, systems={}))
    maps = record["systems"]["SBD2"]
    rows = maps["484.A.14"]["loads"]
    rows[11][:2] = rows[0][:2]
    with pytest.raises(ValueError, match="author pair"):
        report(plan, previous, baseline, record)
    rows.pop()
    with pytest.raises(ValueError, match="coverage"):
        report(plan, previous, baseline, record)
    del maps["484.A.14"]
    with pytest.raises(ValueError, match="maps"):
        report(plan, previous, baseline, record)


def test_reject_wrong_strength_and_impossible_variances(study):
    plan, previous, baseline, record = study["_inputs"]()
    report = study["_report"]
    row = record["systems"]["HiSiaP"]["306.A.12"]
    row["added_trace"] /= 2
    with pytest.raises(ValueError, match="budget"):
        report(plan, previous, baseline, record)
    row["added_trace"] *= 2
    original = row["loads"][0][-1]
    for wrong in (0, 1e6, float("nan")):
        row["loads"][0][-1] = wrong
        with pytest.raises(ValueError, match="variance"):
            report(plan, previous, baseline, record)
    row["loads"][0][-1] = original
    row["loads"][0][2] = 0
    with pytest.raises(ValueError, match="projection"):
        report(plan, previous, baseline, record)
