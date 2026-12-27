"""Check the ligand comparison and limits of remote evidence in MBP."""

from math import exp, log, sqrt
from pathlib import Path
from runpy import run_path

import pytest


@pytest.fixture
def study():
    module = run_path(
        str(Path(__file__).resolve().parents[1] / "examples/replay_mbp_maltose.py")
    )
    return (
        module,
        module["_pinned"]("protocol", module["_PLAN_SHA"]),
        module["_pinned"]("observations", module["_OBS_SHA"]),
    )


def test_same_backbone_proxy_cannot_explain_both_probe_widths(study):
    module, _, _ = study
    report = module["run"]()
    assert report["primary_passes"] is False
    hh, lip, back = (report["tmFRET"][k] for k in ("HH", "lip", "back"))
    for item, ratio, shift in (
        (hh, 1.3 / 2.5, -5.6),
        (lip, 6.5 / 6.2, -10.3),
        (back, 5.5 / 5.3, 2.2),
    ):
        assert exp(item["log_width_ratio"]) == pytest.approx(ratio)
        assert item["mean_shift_angstrom"] == pytest.approx(shift)
        assert all(
            proxy["crystal_shift_angstrom"] * shift > 0 for proxy in item["proxies"]
        )
    assert hh["sensitivity"] == pytest.approx([log(1.04 / 3.04), log(1.56 / 1.96)])
    assert hh["sensitivity"][1] < 0
    assert all(x["sensitivity"][0] < 0 < x["sensitivity"][1] for x in (lip, back))
    for a, b in zip(
        hh["proxies"][1]["results"], lip["proxies"][0]["results"], strict=True
    ):
        assert a["mobile"][1]["log_width_ratio"] == b["mobile"][1]["log_width_ratio"]
        assert a["mobile"][1]["absolute_error"] != b["mobile"][1]["absolute_error"]


def test_improvement_over_matched_pairs_is_insufficient(study):
    module, plan, data = study
    report = module["_score"](plan, data)
    for index, proxy in enumerate(report["tmFRET"]["HH"]["proxies"]):
        assert proxy["controls"] == 10
        for row, raw in zip(proxy["results"][:2], data["comparisons"][:2], strict=True):
            for result in row["mobile"] + [row["carbon"]]:
                assert result["fractional_variance_drop"] > result["control_median"]
                assert result["passes"] is False
            i = index * 11
            nominal = row["mobile"][1]
            ratio = sqrt(raw["C"][1]["values"][i] / raw["A"][i])
            assert exp(nominal["log_width_ratio"]) == pytest.approx(ratio)
            assert nominal["absolute_error"] < row["baseline_errors"]["B"]
            assert nominal["minimum_gain"]["B"] < 0
    # The unit mobile model beats both point estimates only at one primary setting.
    better = [
        r["mobile"][1]["absolute_error"] < min(r["baseline_errors"].values())
        for p in report["tmFRET"]["HH"]["proxies"]
        for r in p["results"][:2]
    ]
    assert better == [False, False, True, False]


def test_direct_edges_withhold_a_result(study):
    module, plan, data = study
    result = module["_score"](plan, data)
    stress = result["tmFRET"]["HH"]["proxies"][0]["results"][2]
    assert stress["cutoff"] == 15 and stress["direct"] == [233]
    assert stress["passes"] is stress["carbon"]["passes"] is None
    assert all(item["passes"] is None for item in stress["mobile"])
    data["sugar_contacts"].append([295, 1])
    assert module["_score"](plan, data)["primary_passes"] is None


def test_synthetic_concordance_requires_both_anchors_and_cutoffs(study):
    module, plan, data = study
    for row in data["comparisons"][:2]:
        for i in (0, 11):
            row["B"][i] = row["A"][i]
            row["I"][i] = row["A"][i]
            # Beat a unit width ratio even at the least pronounced narrowing.
            row["C"][1]["values"][i] = row["A"][i] * 0.75**2
    assert module["_score"](plan, data)["primary_passes"] is True
    row["I"][11] = row["C"][1]["values"][11]
    assert module["_score"](plan, data)["primary_passes"] is False


def test_shared_residue_limits_the_independent_affinity_interpretation(study):
    module, plan, data = study
    report = module["_score"](plan, data)
    binding = report["binding"]
    assert binding["Kd_free_over_bound"] == pytest.approx(13.4)
    assert report["functional_mechanism"] is None
    assert binding["site_separate_in_all_checks"] is False
    assert len(binding["interface_checks"]) == 6
    for row in binding["interface_checks"]:
        assert row["sugar_antibody_contacts"] == {"H": 0, "L": 0}
        assert row["overlap"] == [330] and row["closer_after_binding"]
        if row["cutoff"] == 4.5:
            assert row["mapped_count"] == 26
            assert row["distance_rmse"] == pytest.approx(
                {"1OMP": 1.89708567, "1ANF": 0.61275262}
            )
    for row in data["interface"]:
        row["sugar_site"].remove(330)
    assert module["_score"](plan, data)["binding"]["site_separate_in_all_checks"]
    row["sugar_antibody_contacts"]["L"] = 1
    assert not module["_score"](plan, data)["binding"]["site_separate_in_all_checks"]
    del row["epitope"]["H"]
    with pytest.raises(ValueError, match="antibody"):
        module["_score"](plan, data)


def test_fail_closed_on_mismatched_units_assays_and_variances(study):
    module, plan, data = study
    with pytest.raises(ValueError, match="units"):
        module["_score"](plan, {**data, "distance_unit": "nm"})
    with pytest.raises(ValueError, match="cutoff"):
        module["_score"](plan, {**data, "comparisons": data["comparisons"][:-1]})
    sample = plan["tmFRET"]["samples"]["HH"]
    with pytest.raises(ValueError, match="uncertainty"):
        module["_widths"]({"values": [sample["values"][0], [12, 0.1, 1, 1, 4]]})
    row = data["comparisons"][0]
    row["C"][0]["values"][0] = row["B"][0] + 1
    with pytest.raises(ValueError, match="increase"):
        module["_score"](plan, data)


def test_controls_cannot_be_reused_or_touch_the_sugar(study):
    module, plan, data = study
    group = data["matched"][0]
    group["pairs"][1] = group["pairs"][2]
    with pytest.raises(ValueError, match="control"):
        module["_score"](plan, data)
    group["pairs"][1] = [6, 340]
    with pytest.raises(ValueError, match="control"):
        module["_score"](plan, data)


def test_provenance_and_tolerance(study):
    module, _, _ = study
    with pytest.raises(ValueError, match="unexpected MBP"):
        module["_pinned"]("observations", module["_PLAN_SHA"])
    module["_check"]({"A": [1.0]}, {"A": [1.0 + 1e-9]}, 1e-8)
    with pytest.raises(ValueError, match="coordinate check"):
        module["_check"]({"A": [1.0]}, {"A": [1.0 + 1e-6]}, 1e-8)
