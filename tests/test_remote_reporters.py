"""Guard the masked HiSiaP and SBD2 comparison, including positive controls."""

from math import exp, log
from pathlib import Path
from runpy import run_path

import pytest

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture
def study(monkeypatch):
    monkeypatch.syspath_prepend(str(_EXAMPLES))
    return run_path(str(_EXAMPLES / "forecast_remote_reporters.py"))


def test_retain_all_six_reporters_and_both_coordinate_choices(study):
    result = study["run"]()
    assert result["experimental_values_used"] is False
    assert result["distance_unit"] == "angstrom"
    h, s = result["systems"]["HiSiaP"], result["systems"]["SBD2"]
    assert h["excluded"] == [
        {"positions": [55, 175], "direct_positions": [55, 175]},
        {"positions": [112, 175], "direct_positions": [175]},
        {"positions": [175, 228], "direct_positions": [175]},
    ]
    assert not s["excluded"]
    assert [row["positions"] for row in h["remote"] + s["remote"]] == [
        [58, 134],
        [319, 392],
        [369, 451],
    ]
    assert [x["58"] for x in h["clearances"].values()] == [18.071533, 18.154519]
    for alt in "AB":
        assert 12 < h["clearances"][alt]["175"] < 14
        assert min(s["clearances"][alt].values()) > 18


def test_remote_response_and_attainable_gain_are_distinct(study):
    data = study["run"]()["systems"]
    rows = data["HiSiaP"]["remote"] + data["SBD2"]["remote"]
    for row, n, upper, widths in zip(
        rows,
        [8, 24, 24],
        [1.00641337, 1.00604761, 1.00215373],
        [[0.88291, 0.91923], [0.68172, 0.79824], [0.79263, 0.84487]],
        strict=True,
    ):
        assert len({n for pair in row["controls"] for n in pair}) == 20
        primary = row["primary_estimates"]
        assert [x["cutoff"] for x in primary] == [12, 14]
        assert [x["width_ratio"] for x in primary] == pytest.approx(widths, abs=5e-6)
        assert row["max_gain_factor_against_I"] == pytest.approx(upper, abs=1e-8)
        assert [(s["weight"], s["fraction"]) for s in row["sensitivity"]] == [
            (0.5, 1),
            (2, 1),
            (1, 0.5),
            (1, 0.25),
        ]
        for case in [row, *row["sensitivity"]]:
            for key, count in (("primary", 2), ("all_coordinates", n)):
                assert case[key] == {
                    "comparisons": count,
                    "above_median": count,
                    "gain_possible": 0,
                    "common_width_ratio": None,
                    "possible": False,
                }


def test_reinforced_baseline_caps_gain_across_probe_fractions(study):
    plan = study["_load"]("protocol", study["_PLAN"])
    data = study["_load"]("mechanics", study["_INPUT"])
    report = study["_report"](plan, data)
    for name, system in data["systems"].items():
        entries = report["systems"][name]["remote"]
        start = 0
        for entry, panel in zip(entries, system["panels"], strict=True):
            limit = entry["max_gain_factor_against_I"]
            factors = []
            for row in system["comparisons"]:
                for variant in row["bound"].values():
                    c = variant["C"][1]["values"][start]
                    i = variant["I"][start]
                    factors.append((max(i, c) / min(i, c)) ** 0.5)
                    for free in row["free"].values():
                        for f in (0, 0.1, 0.5, 0.9, 1):
                            a = (1 - f) * free[start]
                            ratio = ((a + f * c) / (a + f * i)) ** 0.5
                            assert max(ratio, 1 / ratio) <= limit + 1e-12
            assert max(factors) == pytest.approx(limit, abs=1e-12)
            start += len(panel["pairs"])


def test_single_observation_must_work_at_every_cutoff(study):
    interval = study["_interval"]
    rules = {"max_error_factor": 1.1, "min_gain_factor": 1.02}
    first = {"width_ratio": 1.0, "baselines": {"I": 1.1, "B": 1 / 1.1}}
    low, high = interval([first], rules)
    assert high == pytest.approx((1.1 / 1.02) ** 0.5)
    assert low == pytest.approx(1 / high)
    second = {"width_ratio": 1.1, "baselines": {"I": 1.0}}
    assert interval([second], rules) is not None
    assert interval([first, second], rules) is None
    assert interval([dict(first, baselines={"I": 1.01})], rules) is None
    assert interval([dict(first, baselines={"I": 1.02})], rules) == pytest.approx(
        [1 / 1.1, 1.0]
    )
    # Satisfying the error and gain limits alone never passes the matched test.
    verdict = study["_verdict"](
        [dict(first, above_median=False, gain_possible=True)], rules
    )
    assert verdict["common_width_ratio"] and not verdict["possible"]


def test_common_interval_agrees_with_direct_log_errors(study):
    rules = {"max_error_factor": 1.1, "min_gain_factor": 1.02}
    rows = [
        {"width_ratio": 0.89, "baselines": {"B": 1, "I": 0.8}},
        {"width_ratio": 0.93, "baselines": {"B": 1, "I": 0.81}},
    ]
    low, high = study["_interval"](rows, rules)
    for i in range(-250, 51):
        y = i / 1000
        direct = True
        for row in rows:
            err = abs(y - log(row["width_ratio"]))
            direct &= err <= log(1.1) and all(
                abs(y - log(b)) - err >= log(1.02) for b in row["baselines"].values()
            )
        assert (low <= exp(y) <= high) == direct


def test_coverage_units_and_disjoint_controls_are_required(study):
    read = study["_load"]
    plan = read("protocol", study["_PLAN"])
    data = read("mechanics", study["_INPUT"])
    with pytest.raises(ValueError, match="unit"):
        study["_report"](plan, dict(data, distance_unit="nm"))
    h = data["systems"]["HiSiaP"]
    del h["comparisons"][0]["bound"]["B"]
    with pytest.raises(ValueError, match="coordinate panel"):
        study["_report"](plan, data)
    pairs = h["panels"][0]["pairs"]
    pairs[2][0] = pairs[1][0]
    with pytest.raises(ValueError, match="reused"):
        study["_report"](plan, data)
    h["geometry"]["A"]["clearance"]["175"] = 16
    with pytest.raises(ValueError, match="direct edges"):
        study["_report"](plan, data)
    with pytest.raises(ValueError, match="unexpected"):
        read("mechanics", study["_PLAN"])
