"""Guards for the published CAP replay and its analytical controls."""

from copy import deepcopy
from pathlib import Path

import pytest


@pytest.fixture
def cap(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import replay_cap_camp_cooperativity

    return replay_cap_camp_cooperativity


def test_statistical_factor_and_midpoint_occupancy(cap):
    result = cap.replay()["binding"]
    assert result["stepwise_kd_ratio"] == 100
    assert result["independent_kd_ratio"] == 4
    assert result["equivalent_site_model"]["intrinsic_kd_ratio"] == 25
    assert result["maximum_one_bound_fraction"] == pytest.approx(5 / 6)
    zero, _, midpoint, _ = result["illustrative_free_ligand_points"]
    assert zero["reported_step_model_fractions"] == (1, 0, 0)
    assert midpoint["free_camp_micromolar"] == pytest.approx(0.4)
    assert midpoint["reported_step_model_fractions"] == pytest.approx(
        (1 / 12, 5 / 6, 1 / 12)
    )
    assert midpoint["matched_independent_model_fractions"] == pytest.approx(
        (0.25, 0.5, 0.25)
    )
    for point in result["illustrative_free_ligand_points"]:
        assert sum(point["reported_step_model_fractions"]) == pytest.approx(1)
    alternative = result["occupancy_equivalent_unequal_independent_sites"]
    assert alternative["reconstructed_stepwise_kd_micromolar"] == pytest.approx(
        (0.04, 4)
    )
    assert alternative["stronger_site_kd_micromolar"] == pytest.approx(0.0404082058)
    assert alternative["weaker_site_kd_micromolar"] == pytest.approx(3.959591794)


def test_itc_and_nmr_quantities_remain_distinct(cap):
    report = cap.replay(with_nmr=True)
    assert report["binding"]["second_minus_first"] == {
        "delta_g_kcal_mol": 2.8,
        "delta_h_kcal_mol": -1.1,
        "minus_t_delta_s_kcal_mol": 3.9,
    }
    nmr = report["nmr"]
    assert nmr["second_minus_first_order_parameter_entropy_estimate_kcal_mol"] == 14.9
    assert nmr["second_minus_first_total_itc_entropy_term_kcal_mol"] == 3.9
    control = nmr["fast_exchange_identifiability_control"]
    assert control["fixed_total_exchange_rate_per_s"] == 1100
    for alternative in control["alternatives"]:
        fraction = alternative["excited_population"]
        relative_shift = alternative["relative_chemical_shift_separation"]
        assert fraction * (1 - fraction) * relative_shift**2 == pytest.approx(0.09)


def test_rejects_unknown_binding_convention_and_inconsistent_energies(cap):
    report = cap.replay()["binding"]
    data = {"constant_convention": "site-specific", "steps": report["reported_steps"]}
    with pytest.raises(ValueError, match="macroscopic"):
        cap._compare_itc(data)
    data["constant_convention"] = "macroscopic sequential dissociation"
    data["steps"] = deepcopy(data["steps"])
    data["steps"][0]["delta_g_kcal_mol"] += 1
    with pytest.raises(ValueError, match="energy terms do not close"):
        cap._compare_itc(data)


def test_cap_cookbook_credits_only_executed_branches(cap):
    import allomt

    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("CAP ITC branch"), allomt.attribution():
        itc = cap.replay()
        bibliography = ackredit.get_attribution().report("bibtex")
    assert "nmr" not in itc
    assert itc["binding"]["attribution"]["status"] == "recorded"
    assert "10.1038/nsmb1132" in bibliography
    assert "10.1016/S0021-9258(18)85018-9" in bibliography
    with ackredit.session("CAP ITC and NMR branches"), allomt.attribution():
        report = cap.replay(with_nmr=True)
        bibliography = ackredit.get_attribution().report("bibtex")
    assert report["nmr"]["attribution"]["status"] == "recorded"
    assert all(
        use["item_id"] == cap.CAP["id"] for use in report["nmr"]["attribution"]["uses"]
    )
    assert "10.1073/pnas.2007201117" not in bibliography
    assert "10.1021/acs.jctc.8b01197" not in bibliography
