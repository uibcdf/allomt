"""Regressions for the protein intervention and the boundary of the binding evidence."""

from pathlib import Path
from runpy import run_path

import pytest


@pytest.fixture
def study():
    module = run_path(
        str(Path(__file__).resolve().parents[1] / "examples/replay_a2a_minigs.py")
    )
    return (
        module,
        module["_pinned"]("protocol", module["_PLAN_SHA"]),
        module["_pinned"]("observations", module["_OBS_SHA"]),
    )


def test_effect_is_smaller_than_the_control_median_in_every_comparison(study):
    module, plan, data = study
    report = module["_score"](plan, data)
    assert report["primary_passes"] is False
    for name, reporter in report["reporters"].items():
        assert reporter["controls"] == 10
        assert reporter["passes_by_variant"] == {
            "primary": False,
            "common": False,
            "agonist": False,
        }
        assert len(reporter["results"]) == 12
        for row in reporter["results"]:
            for v in row["mobile"]:
                assert 0 < v["drop_from_B"] < v["median_control_drop"]
                assert v["passes"] is False
                assert v["controls_exceeded"] <= 2
            if name == "primary":
                nominal = next(m for m in row["mobile"] if m["weight"] == 1)
                assert (nominal["drop_from_B"] > row["implicit_drop"]) == (
                    row["cutoff"] == 12
                )
    reporter = report["reporters"]["primary"]
    assert reporter["crystal_shift_angstrom"] == pytest.approx(
        {"AC": -0.309484, "BD": -0.304319}
    )
    rows = [r for r in reporter["results"] if r["variant"] == "primary"]
    assert [r["mobile"][1]["drop_from_B"] for r in rows] == pytest.approx(
        [0.00040837, 0.00040611, 0.00001197, 0.00001156], abs=5e-9
    )
    assert [r["mobile"][1]["controls_exceeded"] for r in rows] == [2, 2, 0, 0]


def test_a_selective_synthetic_change_must_pass_both_copies_and_cutoffs(study):
    module, plan, data = study
    primary = [r for r in data["comparisons"] if r["variant"] == "primary"]
    for row in primary:
        row["C"][1]["values"][0] = row["B"][0] / 2
    assert module["_score"](plan, data)["primary_passes"] is True
    for row in primary:
        predicted = row["C"][1]["values"]
        predicted[0] = row["I"][0]
        assert module["_score"](plan, data)["primary_passes"] is False
        predicted[0] = row["B"][0] / 2
    row = primary[-1]
    for n in range(2, 12):
        row["C"][1]["values"][n] = row["B"][n] / 2
    assert module["_score"](plan, data)["primary_passes"] is False


def test_assay_conditions_and_uncertainties_stay_outside_the_mechanical_rule(study):
    module, plan, data = study
    result = module["run"]()
    assay = result["binding"]
    assert assay["Ki_without_over_with"] == pytest.approx(4600 / 430)
    assert assay["ratio_sensitivity"] == pytest.approx([4300 / 510, 4900 / 350])
    assert not assay["distance_variance_measured"]
    assert result["functional_mechanism"] is None
    plan["binding"]["Ki_nM"].reverse()
    assert module["_score"](plan, data)["reporters"] == result["reporters"]
    plan["binding"]["reported_plus_minus_nM"][0] = 431
    with pytest.raises(ValueError, match="reported error"):
        module["_score"](plan, data)


def test_nonidentical_crystal_copies_have_separate_observed_interfaces(study):
    module, plan, data = study
    result = module["_score"](plan, data)
    assert result["common_receptor_nodes"] == 272
    assert result["common_partner_nodes"] == 181
    for code, n, g, closest, sizes in (
        ("AC", 279, 196, 25.306337, [23, 24, 27]),
        ("BD", 284, 185, 25.627043, [21, 22, 26]),
    ):
        site = result["sites"][code]
        assert (
            site["receptor_nodes_observed"] == n and site["partner_nodes_observed"] == g
        )
        assert site["closest_angstrom"] == pytest.approx(closest)
        assert site["separate"]
        assert [row["agonist_site"] for row in site["checks"]] == [16, 18, 21]
        assert [row["protein_site"] for row in site["checks"]] == sizes
    assert result["sites"]["AC"]["checks"][1]["outside_common_map"] == [208, 210, 211]


@pytest.mark.parametrize("cause", ["shared", "direct"])
def test_overlap_outside_the_common_axis_or_direct_contact_withholds_decision(
    study, cause
):
    module, plan, data = study
    source = data["maps"][1]
    row = source["contacts"][-1]
    if cause == "shared":
        row["RL"].append(211)
    else:
        source["closest_LG"] = 4.8
        row["LG"] = 2
    result = module["_score"](plan, data)
    assert result["primary_passes"] is None
    assert not result["sites"]["AC"]["separate"]
    assert result["sites"]["BD"]["separate"]
    for item in result["reporters"]["primary"]["results"]:
        assert (item["passes"] is None) == (item["copy"] == "AC")


def test_disallow_cross_copy_or_incomplete_maps(study):
    module, plan, data = study
    a, b = data["maps"][1:]
    b["chains"][-1] = a["chains"][-1]
    with pytest.raises(ValueError, match="assignment"):
        module["_score"](plan, data)
    b["chains"][-1] = "D"
    a["partner"].remove(40)
    with pytest.raises(ValueError, match="coverage"):
        module["_score"](plan, data)


def test_checks_both_geometries_and_disjoint_control_endpoints(study):
    module, plan, data = study
    group = data["matched"][0]
    group["geometry"][1][1][0] += 12
    with pytest.raises(ValueError, match="unmatched"):
        module["_score"](plan, data)
    group["geometry"][1][1][0] -= 12
    group["pairs"][1][0] = group["pairs"][2][1]
    with pytest.raises(ValueError, match="ineligible"):
        module["_score"](plan, data)


def test_reordering_assemblies_preserves_every_scored_comparison(study):
    module, plan, data = study
    baseline = module["_score"](plan, data)
    for rows in (plan["selection"]["assemblies"], data["maps"]):
        rows[1:] = rows[1:][::-1]
    for panel in data["matched"]:
        for geometry in panel["geometry"]:
            geometry.reverse()
    data["comparisons"].sort(key=lambda row: (row["cutoff"], row["copy"] == "AC"))
    swapped = module["_score"](plan, data)
    assert swapped["sites"] == baseline["sites"]
    for name, old in baseline["reporters"].items():
        current = swapped["reporters"][name]
        current["results"].sort(key=lambda row: (row["cutoff"], row["copy"]))
        assert current == old


def test_direct_network_edge_invalidates_only_the_affected_pair(study):
    module, plan, data = study
    for index, geometry in enumerate(data["matched"][0]["geometry"]):
        geometry[0][1] = 13.5 if index == 0 else 15.0
    for row in data["comparisons"]:
        if row["copy"] == "AC" and row["cutoff"] == 14:
            row["footprint"].append(88)
    result = module["_score"](plan, data)
    assert result["primary_passes"] is None
    assert result["reporters"]["secondary"]["passes_by_variant"]["primary"] is False
    for row in result["reporters"]["primary"]["results"]:
        if row["copy"] == "AC" and row["cutoff"] == 14:
            assert row["direct"] == [88] and row["passes"] is None
        else:
            assert row["passes"] is False


def test_bad_variance_missing_run_or_wrong_units_fails_closed(study):
    module, plan, data = study
    with pytest.raises(ValueError, match="units"):
        module["_score"](plan, {**data, "distance_unit": "nm"})
    with pytest.raises(ValueError, match="condition"):
        module["_score"](plan, {**data, "comparisons": data["comparisons"][:-1]})
    row = data["comparisons"][0]
    row["C"][1]["values"][0] = float("nan")
    with pytest.raises(ValueError, match="variance"):
        module["_score"](plan, data)
    row["C"][1]["values"][0] = 2 * row["B"][0]
    with pytest.raises(ValueError, match="increase"):
        module["_score"](plan, data)


def test_protocol_and_observation_pins_and_remeasurement(study):
    module, _, _ = study
    with pytest.raises(ValueError, match="unexpected A2A"):
        module["_pinned"]("observations", module["_PLAN_SHA"])
    module["_check"]({"values": [1.0]}, {"values": [1.000000001]}, 1e-8)
    for bad in (1.001, float("nan"), True):
        with pytest.raises(ValueError, match="coordinate"):
            module["_check"]([1.0], [bad], 1e-8)
    with pytest.raises(ValueError, match="coordinate"):
        module["_check"]([1], [True], 1e-8)
