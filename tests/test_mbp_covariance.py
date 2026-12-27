"""Guard the MBP chemistry assignments and the scale-free correlation bound."""

from math import sqrt
from pathlib import Path
from runpy import run_path

import pytest

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture
def study(monkeypatch):
    monkeypatch.syspath_prepend(str(_EXAMPLES))
    return run_path(str(_EXAMPLES / "replay_mbp_covariance.py"))


def test_chemistry_specific_evidence_and_smoothing(study):
    result = study["run"]()
    assert not result["independent_validation"]
    assert result["pair"] == [322, 278]
    specific = result["chemistry_specific"]
    assert specific["Fe"] is None
    nominal = specific["Ru"]["nominal"]
    states = nominal["states"]
    assert [s["mean"] for s in states] == pytest.approx([39.589949, 45.545087])
    assert [s["sd"] for s in states] == pytest.approx([2.904161, 2.668431])
    for scenario in specific["Ru"].values():
        for row in scenario["states"]:
            assert 0.99 < row["area"] < 1.02
            assert abs(row["efficiency_residual"]) < 0.0005
            assert row["unsmoothed_sd"] ** 2 == pytest.approx(row["sd"] ** 2 - 1)
    for key, expected in (
        ("as_plotted", [0.62689117, 0.62118632]),
        ("without_kernel", [0.60286333, 0.58595299]),
    ):
        values = [
            x["point"]["min_max_abs_rho"]
            for x in nominal[key]["comparisons"]
            if x["model"] == "C"
        ]
        assert values == pytest.approx(expected)


def test_fe_efficiency_cannot_fix_a_width(study):
    fe = study["run"]()["efficiencies"]["Fe"]
    assert fe["R0"] == 41.8 and fe["density_panel"] is None
    for state, expected in zip(fe["states"], (0.580491, 0.379839), strict=True):
        examples = state["examples"]
        single = examples["single_distance"]
        near, far = examples["two_distances"]
        w = examples["near_probability"]
        transfer = study["_transfer"]
        assert state["predicted"] == pytest.approx(expected, abs=1e-6)
        assert transfer(single, 41.8) == pytest.approx(state["predicted"])
        assert w * transfer(near, 41.8) + (1 - w) * transfer(
            far, 41.8
        ) == pytest.approx(state["predicted"])
        assert examples["two_point_sd"] > 3.9


def test_all_witnesses_reconstruct_both_widths(study):
    report = study["run"]()
    cases = []
    for data in report["chemistry_specific"]["Ru"].values():
        cases.extend(("Ru", data[k]) for k in ("as_plotted", "without_kernel"))
    for data in report["shared_geometry"].values():
        cases.extend(data.items())
    assert len(cases) == 30
    checked = 0
    for key, case in cases:
        obs = report["observations"][key]
        for row in case["comparisons"]:
            assert row["interval"]["min_max_abs_rho"] <= row["point"]["min_max_abs_rho"]
            for name, error in (
                ("point", 0),
                ("interval", obs["reading_error_angstrom"]),
            ):
                value = row[name]
                assert not value["common_possible"]
                assert value["triangle_gap"] > 0.68
                t = value["witness"]["free_backbone_sd"]
                corr = value["witness"]["rho"]
                assert max(map(abs, corr)) == pytest.approx(value["min_max_abs_rho"])
                for probe, scale, rho, target in zip(
                    case["probe_sd"],
                    [t, row["backbone_ratio"] * t],
                    corr,
                    obs["widths_angstrom"],
                    strict=True,
                ):
                    width = sqrt(probe**2 + scale**2 + 2 * probe * scale * rho)
                    assert abs(width - target) <= error + 1e-10
                checked += 1
    assert checked == 360


def test_opposite_signs_are_not_identified(study):
    result = study["run"]()
    ru = result["chemistry_specific"]["Ru"]["nominal"]["as_plotted"]
    row = next(r for r in ru["comparisons"] if r["model"] == "C" and r["cutoff"] == 14)
    assert row["point"]["witness"]["rho"] == pytest.approx([-0.62118632, 0.62118632])
    widths = result["observations"]["Ru"]["widths_angstrom"]
    for y, p, t in zip(
        widths, ru["probe_sd"], (3.5, 3.5 * row["backbone_ratio"]), strict=True
    ):
        rho = (y * y - p * p - t * t) / (2 * p * t)
        assert -1 < rho < 0


def test_common_correlation_including_a_nonzero_solution(study):
    solve = study["_bound"]
    independent = solve([3, 8], 2, [5, 2 * sqrt(32)], 0)
    assert independent["common_possible"]
    assert independent["min_max_abs_rho"] == 0
    # t=3 and rho=-1 make the two radii 1 and 2 on opposite probe lengths.
    tangent = solve([2, 1], 1, [1, 2], 0)
    assert tangent["common_possible"]
    assert tangent["min_max_abs_rho"] == pytest.approx(sqrt(3) / 2)
    with_error = solve([1, 1], 1, [2, 2.2], 0.1)
    assert with_error["common_possible"] and with_error["min_max_abs_rho"] == 0
    assert not solve([1, 1], 1, [2, 2.2], 0)["common_possible"]


def test_exhaustion_of_covariance_and_absent_backbone(study):
    solve = study["_bound"]
    limits = solve([1, 1], 1, [1, 3], 0)
    assert not limits["common_possible"]
    assert limits["min_max_abs_rho"] == pytest.approx(1)
    assert limits["witness"]["rho"] == pytest.approx([-1, 1])
    impossible = solve([1, 1], 1, [1, 3.1], 0)
    assert impossible["min_max_abs_rho"] is None and impossible["witness"] is None
    # This time the sum of observed widths is too small.
    assert not solve([5, 1], 1, [1, 1], 0)["common_possible"]
    zero = solve([2, 2], 1, [2, 2], 0)
    assert zero["witness"] == {"free_backbone_sd": 0, "rho": [None, None]}
    for value in (0, -1, float("nan"), float("inf")):
        with pytest.raises(ValueError, match="scale"):
            solve([1, 1], value, [1, 2], 0)


def test_density_must_be_normalised_and_match_the_other_panel(study):
    triangle = study["_integrate"]([(1, 0), (2, 1), (3, 0)], 2)
    assert triangle["sd"] == pytest.approx(sqrt(1 / 6))
    with pytest.raises(ValueError, match="area"):
        study["_integrate"]([(1, 0), (2, 1)], 1)
    plan = study["_pinned"](
        study["_DATA"] / "mbp_covariance_protocol.json", study["_PLAN"]
    )
    data = study["_pinned"](
        study["_DATA"] / "mbp_covariance_readings.json", study["_READINGS"]
    )
    ru = study["_efficiencies"](data["8A"], plan)["Ru"]
    ru["states"][0]["predicted"] -= 0.05
    with pytest.raises(ValueError, match="8A"):
        study["_ruthenium"](data["1C"], plan, ru, "nominal")
    data["8A"]["x"][3] += 3
    with pytest.raises(ValueError, match="tick"):
        study["_efficiencies"](data["8A"], plan)


def test_gold_fragments_and_foreign_paper(study, tmp_path):
    m = run_path(str(_EXAMPLES / "_mbp_covariance_panels.py"))
    pixels = bytes([204, 204, 0, 0, 204, 204, 0, 255, 0, 204, 204, 0])
    assert list(m["_points"](pixels, 4, [204, 204, 0], [0, 4, 0, 1])) == [
        (0, 0),
        (3, 0),
    ]
    points = [(0, 0), (1, 1), (2, 2), (2, 3), (3, 4), (6, 0), (6, 1), (8, 5)]
    spec = {"solid_area": 5, "dash_area": [2, 3], "crossing": [1, 2], "solid_stride": 1}
    assert m["_gold_traces"](points, spec) == [[[0, 0], [2, 2.5], [3, 4]], [[6, 0.5]]]
    pdf = tmp_path / "wrong.pdf"
    pdf.write_bytes(b"%PDF")
    with pytest.raises(ValueError, match="Gordon PDF"):
        study["run"](paper=pdf)
