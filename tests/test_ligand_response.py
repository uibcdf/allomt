"""Guard the projection of matched mechanical responses onto one distance."""

from math import sqrt
from pathlib import Path
from runpy import run_path

import pytest

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture
def study(monkeypatch):
    monkeypatch.syspath_prepend(str(_EXAMPLES))
    return run_path(str(_EXAMPLES / "compare_ligand_response.py"))


def test_replay_all_reporters_and_matched_controls(study):
    data = study["run"]()
    assert data["experimental_values_used"] is False
    h, s = data["systems"]["HiSiaP"], data["systems"]["SBD2"]
    assert (h["primary"], s["primary"]) == ("306.A", "484.A")
    assert (len(h["maps"]), len(s["maps"])) == (4, 8)
    panels = [
        p for system in (h, s) for row in system["maps"].values() for p in row["panels"]
    ]
    assert len(panels) == 20
    assert all(p["controls"] == 10 for p in panels)
    for p in panels:
        scores = p["reporter"]
        assert 0.07 < scores["gap_over_B"] < 0.11
        assert 0 < scores["visible_fraction"] < 0.008
        assert 0.98 < scores["other_fraction"] < 1
        assert 0.2 < scores["other_remote_fraction"] < 0.55
    for system, pair, index, gaps, visible in (
        (h, [58, 134], 0, [0.102482, 0.098280], [0.003027, 0.007332]),
        (s, [319, 392], 0, [0.096779, 0.087914], [0.002702, 0.002884]),
        (s, [369, 451], 1, [0.084003, 0.075632], [0.000187, 0.000749]),
    ):
        for cutoff, gap, share in zip((12, 14), gaps, visible, strict=True):
            row = system["maps"][f"{system['primary']}.{cutoff}"]["panels"][index]
            assert row["positions"] == pair
            assert row["reporter"]["gap_over_B"] == pytest.approx(gap, abs=1e-6)
            assert row["reporter"]["visible_fraction"] == pytest.approx(share, abs=1e-6)
    last = s["maps"]["484.A.14"]["panels"][1]
    assert last["control_median"]["gap_over_B"] == pytest.approx(0.085920, abs=1e-6)
    assert last["reporter"]["gap_over_B"] < last["control_median"]["gap_over_B"]


def test_operator_denominator_depends_on_terminal_coverage(study):
    plan, previous, record = study["_inputs"]()
    maps = study["_report"](plan, previous, record)["systems"]["SBD2"]["maps"]
    raw = record["systems"]["SBD2"]
    for alt in "AB":
        for cutoff in (12, 14):
            long, short = (f"{end}.{alt}.{cutoff}" for end in (484, 481))
            assert 0.93 < maps[long]["relaxed_over_fixed_trace"] < 0.97
            assert 0.009 < maps[long]["operator"]["gap_over_B"] < 0.012
            assert 0.08 < maps[short]["operator"]["gap_over_B"] < 0.09
            assert raw[long]["operator"][0] > 7 * raw[short]["operator"][0]
            assert raw[long]["operator"][3] == pytest.approx(
                raw[short]["operator"][3], rel=0.03
            )


def test_projection_and_sites_are_different_partitions(study):
    metrics = study["_load_metrics"]
    # A displacement difference equal to f has length sqrt(2) and work 2.
    along = metrics([2, 1, 1, sqrt(2), 0, 0], 2)
    assert along["visible_fraction"] == pytest.approx(1)
    assert along["gap_over_B"] == pytest.approx(1 / sqrt(2))
    assert along["change_cosine"] == pytest.approx(0)
    hidden = metrics([2, 1, 2, 1, 1, 0.5], 0)
    assert hidden["change_cosine"] == 1
    assert hidden["visible_fraction"] == 0
    assert hidden["other_fraction"] == 1
    assert hidden["other_remote_fraction"] == 0.25
    # Even a displacement solely at the loaded sites can be invisible.
    transverse = metrics([2, 1, 1, 2, 0, 0], 0)
    assert transverse["visible_fraction"] == transverse["other_fraction"] == 0
    assert transverse["change_cosine"] == -1


def test_undefined_visibility_and_alignment(study):
    result = study["_load_metrics"]([1, 0, 0, 0, 0, 0], 0)
    assert result["gap_over_B"] == 0
    for key in (
        "visible_fraction",
        "other_fraction",
        "other_remote_fraction",
        "change_cosine",
    ):
        assert result[key] is None
    assert study["_summary"]([0, None, 1]) is None


@pytest.mark.parametrize(
    "norms, extension",
    [
        ([0, 1, 1, 1, 0, 0], 1),
        ([1, 1, 1, 3, 0, 0], 1),
        ([1, 1, 3, 1, 0, 0], 1),
        ([1, 1, 1, 1, 0, 1], 1),
        ([1, 1, 1, 1, 0.9, 0], 1),
        ([1, 1, 1, 1, 0, 0], float("nan")),
    ],
)
def test_inconsistent_response_rejected(study, norms, extension):
    with pytest.raises(ValueError):
        study["_load_metrics"](norms, extension)


def test_ordered_pairs_and_separate_panel_medians(study):
    # Opposite signs give the same squared projection.
    panels = [{"pairs": [[3, 1], [2, 3], [1, 2]]}, {"pairs": [[2, 4], [4, 5]]}]
    rows = [[*p, 1, 1, 1, 1, 0, 0] for panel in panels for p in panel["pairs"]]
    ref = {
        "I": [2] * 5,
        "C": [
            {"weight": 0.5, "values": [2] * 5},
            {"weight": 1, "values": [1, 2, 3, 3, 3]},
        ],
    }
    first, second = study["_panel_results"](panels, rows, ref)
    assert (
        first["reporter"]["visible_fraction"]
        == second["reporter"]["visible_fraction"]
        == 0.5
    )
    assert first["control_median"]["visible_fraction"] == 0.25
    assert second["control_median"]["visible_fraction"] == 0.5
    with pytest.raises(ValueError):
        study["_panel_results"](panels, rows[:-1], ref)
    rows[0][:2] = [1, 3]
    with pytest.raises(ValueError, match="author pair"):
        study["_panel_results"](panels, rows, ref)


def test_units_coverage_and_stiffness_checks(study):
    plan, previous, record = study["_inputs"]()
    report = study["_report"]
    with pytest.raises(ValueError, match="units"):
        report(plan, previous, dict(record, distance_unit="nanometer"))
    with pytest.raises(ValueError, match="units"):
        report(plan, previous, dict(record, unit="angstrom"))
    with pytest.raises(ValueError, match="system"):
        report(plan, previous, dict(record, systems={}))
    settings = record["systems"]["HiSiaP"]
    settings["306.A.12"]["added_trace"] = 1e6
    with pytest.raises(ValueError, match="trace"):
        report(plan, previous, record)
    del settings["306.A.12"]
    with pytest.raises(ValueError, match="maps"):
        report(plan, previous, record)
