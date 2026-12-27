"""Guard the frozen TPX2 peptide calibration, attribution of contacts and exclusions."""

from pathlib import Path
from runpy import run_path

import pytest


@pytest.fixture
def study():
    replay = run_path(
        str(Path(__file__).resolve().parents[1] / "examples/replay_aurora_a_partner.py")
    )
    plan = replay["_pinned"]("protocol", replay["_PLAN_SHA"])
    observed = replay["_pinned"]("observations", replay["_OBS_SHA"])
    return replay["_score"], plan, observed


def test_mobile_peptide_decrease_is_weaker_than_matched_controls(study):
    score, plan, observed = study
    report = score(plan, observed)
    assert report["mechanical_criterion"] is False
    assert report["independent_functional_support"] is None
    assert len(report["geometry"]["pairs"]) == 12
    assert report["geometry"]["eligible_ordered_pairs"] == 588
    for panel, count, rate, middle, implicit in zip(
        report["panels"],
        [1, 0],
        [0.01892574, 0.00967990],
        [0.04652154, 0.02699155],
        [0.00058160, 0.01080884],
        strict=True,
    ):
        unit, half, double = panel["by_weight"]
        assert all(not item["exceeds_median"] for item in (half, unit, double))
        assert all(
            item["controls_below_primary"] == count for item in (half, unit, double)
        )
        assert unit["exceeds_implicit"] == (rate > implicit)
        assert half["exceeds_implicit"] is double["exceeds_implicit"] is None
        assert unit["control_median"] == pytest.approx(middle)
        primary = unit["contrasts"][0]
        assert primary["mobile_decrease"] == pytest.approx(rate)
        assert primary["implicit_decrease"] == pytest.approx(implicit, abs=1e-8)
        assert primary["C_minus_B"] < 0 < primary["C_minus_A"] < primary["B_minus_A"]
        assert primary["B_minus_A"] + primary["C_minus_B"] == pytest.approx(
            primary["C_minus_A"]
        )
        assert (
            half["contrasts"][0]["mobile_decrease"]
            < rate
            < double["contrasts"][0]["mobile_decrease"]
        )


def test_keep_direct_contacts_separate_from_remote_changes(study):
    score, plan, observed = study
    report = score(plan, observed)
    assert report["heavy_residue_pairs"] == 63
    assert report["heavy_atom_pairs"] == 487
    first, second = report["panels"]
    assert first["edges_by_peptide_segment"] == [28, 9]
    assert second["edges_by_peptide_segment"] == [105, 47]
    assert first["direct_reporter_contacts"] == {"primary": [], "pilot": []}
    assert second["direct_reporter_contacts"] == {"primary": [], "pilot": [283]}
    observed["heavy_contacts"]["residue_pair_counts"].append([284, 10, 1])
    rejected = score(plan, observed)
    assert rejected["mechanical_criterion"] is None
    assert all(row["passes_both_controls"] is None for row in rejected["panels"])


def test_true_result_needs_both_cutoffs_and_strict_advantage(study):
    score, plan, data = study
    for row in data["comparisons"]:
        row["C"][0]["relative"][0] = 0.8 * row["B"]["relative"][0]
    assert score(plan, data)["mechanical_criterion"] is True
    row = data["comparisons"][1]
    row["I"]["relative"][0] = row["C"][0]["relative"][0]
    assert score(plan, data)["mechanical_criterion"] is False


def test_moving_reference_does_not_establish_an_internal_change(study):
    score, plan, data = study
    path = data["controls"]["path"]
    leaf = data["controls"]["pendant"]
    assert leaf["raw"][0][1] > path["raw"][0][1]
    assert leaf["common"] == path["common"]
    assert leaf["relative"] == path["relative"] == [2]
    assert data["controls"]["bridge"]["relative"] == [1]
    for row in data["comparisons"]:
        unit = row["C"][0]
        assert unit["raw"][0][0] > row["B"]["raw"][0][0]
        assert unit["common"][0][0] < row["B"]["common"][0][0]
    leaf["common"] = leaf["raw"]
    with pytest.raises(ValueError, match="receptor reference"):
        score(plan, data)


def test_reject_missing_states_bad_units_and_incompatible_maps(study):
    score, plan, data = study
    row = data["comparisons"][0]
    row["cutoff"]["unit"] = "nm"
    with pytest.raises(ValueError, match="cutoff"):
        score(plan, data)
    row["cutoff"]["unit"] = "angstrom"
    peptide = data["maps"]["1OL5"]["B"]
    peptide[0][0] = 8
    with pytest.raises(ValueError, match="peptide map"):
        score(plan, data)
    peptide[0][0] = 7
    del row["A"]
    with pytest.raises(ValueError, match="missing state"):
        score(plan, data)


def test_control_reuse_or_direct_contact_invalidates_matching(study):
    score, plan, data = study
    pairs = data["geometry"]["pairs"]
    data["heavy_contacts"]["residue_pair_counts"].append([pairs[2][0], 10, 1])
    with pytest.raises(ValueError, match="control touches"):
        score(plan, data)
    pairs[3] = pairs[2]
    with pytest.raises(ValueError, match="reused"):
        score(plan, data)


def test_source_labels_are_distinct_from_node_positions(study):
    score, plan, data = study
    baseline = score(plan, data)
    for entry in data["maps"].values():
        for axis in entry.values():
            for residue in axis:
                residue[2] += 700
                residue[3] += 900
                residue[4] = str(int(residue[4]) + 10000)
    assert score(plan, data) == baseline
    data["comparisons"][0]["edges"]["cross_nodes"][0][1] = -1
    with pytest.raises(ValueError, match="unmapped interface edge"):
        score(plan, data)
