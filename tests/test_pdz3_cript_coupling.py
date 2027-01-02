"""Check mutation-cycle eligibility and the frozen PDZ3 Cookbook comparison."""

import os
from math import log
from pathlib import Path

import pytest


@pytest.fixture
def driver(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import compare_pdz3_cript_coupling

    return compare_pdz3_cript_coupling


def test_cycle_reconstructs_the_author_sign_and_keeps_missing_arms(driver):
    arms = (2.0, 3.0, 4.0, 1.5)
    factor = 4.0
    estimate = 0.562 * log(factor)
    result = driver._cycle(arms, estimate, 0.02, factor)
    assert result["reconstructed_coupling_kcal_mol"] == pytest.approx(estimate)
    assert result["reported_error_kcal_mol"] == 0.02
    assert driver._cycle((*arms[:3], None), estimate, 0.02, factor) is None
    with pytest.raises(ValueError, match="reconstruction disagrees"):
        driver._cycle(arms, -estimate, 0.02, factor)


def test_eligibility_preserves_contact_mismatch_and_exposed_outcome(driver):
    forecast = {
        "receptor": {
            "328": {"name": "ILE", "minimum_peptide_heavy_distance_angstrom": 3.0},
            "330": {"name": "GLY", "minimum_peptide_heavy_distance_angstrom": 4.5},
            "400": {"name": "PHE", "minimum_peptide_heavy_distance_angstrom": 6.2},
        },
        "cutoffs": {},
    }
    for variant, reason in (
        ("V328A", "unmapped or mismatched reference residue"),
        ("G330A", "direct peptide contact"),
        ("F400A", "reported outcome previously seen"),
    ):
        assert driver._eligibility(forecast, variant, "P-3", {})[1] == [reason]


def test_pdz3_cookbook_replays_frozen_scores_and_credits_the_measured_branch(driver):
    root = os.getenv("ALLOMT_MILESTONE_DATA")
    if root is None:
        pytest.skip("Set ALLOMT_MILESTONE_DATA to the checksum-verified shared inputs")
    ackredit = pytest.importorskip("ackredit")
    pytest.importorskip("scipy")
    data = Path(root)
    with ackredit.session("PDZ3 Cookbook regression"):
        result = driver.evaluate(
            data / "replays/pdz3-cript/issue-100/forecast.json",
            data / "references/pdz3-cript/pnas.2007201117.sd01.xlsx",
        )
        driver._cite(ackredit, "evaluate")
        bibliography = ackredit.get_attribution().report("bibtex")
    assert driver.DOI in bibliography
    assert "10.2307/1412159" in bibliography
    assert "10.1021/acs.jctc.8b01197" not in bibliography
    assert "10.2210/pdb1be9/pdb" not in bibliography
    assert result["forecast_sha256"] == (
        "6c41f21ea41f5a75755d94df7c612dfdc779639489adced171473f2060d18635"
    )
    observations = result["observations"]
    assert [
        sum(row["cycle"] is not None for row in observations[p]) for p in observations
    ] == [32, 31]
    for cutoff in (8, 7, 9):
        for comparison in result["comparison"][cutoff].values():
            assert comparison["eligible"] == 22
            ranks = comparison["rank_comparison"]
            assert max(
                ranks[m]["spearman"] for m in ("weighted_route", "weighted_conductance")
            ) < max(
                ranks[m]["spearman"]
                for m in ("unit_hops", "unit_conductance", "ca_distance")
            )
