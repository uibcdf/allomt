"""Guard elementary kinetic interpretation and the independent worked cases."""

import os
from dataclasses import replace
from math import log
from pathlib import Path

import pytest

import allomt as allo


@pytest.fixture
def model():
    context = allo.BindingCycleContext(
        "analytic target",
        "matched preparation",
        allo.ThermodynamicQuantity(298.15, "K"),
        "1 mol/L",
    )
    return allo.BindingRateObservation(
        context,
        "ligand",
        "reference",
        allo.ThermodynamicQuantity(2e6, "L/(mol*s)", (2e6, 2e6)),
        allo.ThermodynamicQuantity(2, "1/s", (2, 2)),
        "analytic model",
    )


def test_equilibrium_comparator_retains_dependence_and_real_mismatch(model):
    equilibrium = allo.EquilibriumBindingObservation(
        model.context,
        model.ligand,
        model.condition,
        allo.ThermodynamicQuantity(1e-6, "mol/L"),
        "rate_derived",
        "same fitted rates",
    )
    assessment = allo.assess_binding_rates(
        model, equilibrium=equilibrium, log_tolerance=1e-12
    )
    assert assessment.kinetic_kd.value == pytest.approx(1e-6)
    assert assessment.residence_time.value == pytest.approx(0.5)
    assert assessment.dissociation_half_time.value == pytest.approx(log(2) / 2)
    assert assessment.equilibrium_status == "rate_derived"
    assert assessment.point_within_tolerance
    observed = replace(
        equilibrium, basis="independent", kd=allo.ThermodynamicQuantity(2e-6, "mol/L")
    )
    mismatch = allo.assess_binding_rates(model, equilibrium=observed, log_tolerance=0.1)
    assert mismatch.equilibrium_status == "independent"
    assert mismatch.equilibrium_log_residual.value == pytest.approx(-log(2))
    assert not mismatch.point_within_tolerance
    with pytest.raises(ValueError, match="exact rate context"):
        allo.assess_binding_rates(
            model, equilibrium=replace(observed, condition="other")
        )


def test_off_only_supports_washout_but_not_affinity_or_association(model):
    off_only = replace(model, association=None)
    assert allo.assess_binding_rates(off_only).kinetic_kd is None
    assert allo.assess_binding_rates(off_only).residence_time.value == 0.5
    washout = allo.predict_binding_fraction(
        off_only,
        free_ligand=allo.ThermodynamicQuantity(0, "mol/L"),
        initial_fraction=0.6,
        delay=allo.ThermodynamicQuantity(log(2) / 2, "s"),
    )
    assert washout.fraction.value == pytest.approx(0.3)
    assert washout.fraction.bounds == pytest.approx((0.3, 0.3))
    unavailable = allo.predict_binding_fraction(
        off_only,
        free_ligand=allo.ThermodynamicQuantity(1e-6, "mol/L"),
        initial_fraction=0,
        delay=allo.ThermodynamicQuantity(1, "s"),
    )
    assert unavailable.fraction is None
    assert unavailable.attribution["references"] == []


def test_rate_scaling_preserves_equilibrium_but_changes_transient(model):
    slower = replace(
        model,
        condition="treated",
        association=allo.ThermodynamicQuantity(2e5, "L/(mol*s)", (2e5, 2e5)),
        dissociation=allo.ThermodynamicQuantity(0.2, "1/s", (0.2, 0.2)),
    )
    result = allo.compare_binding_rates(model, slower, log_margin=1e-9)
    assert result.association_log_ratio.value == pytest.approx(-log(10))
    assert result.dissociation_log_ratio.value == pytest.approx(-log(10))
    assert result.kd_log_ratio.value == pytest.approx(0, abs=1e-15)
    assert result.directions == ("decreased", "decreased", "within_margin")
    free = allo.ThermodynamicQuantity(1e-6, "mol/L")
    delay = allo.ThermodynamicQuantity(1, "s")
    f, s = [
        allo.predict_binding_fraction(
            row, free_ligand=free, initial_fraction=0, delay=delay
        ).fraction.value
        for row in (model, slower)
    ]
    assert f > s
    assert allo.assess_binding_rates(model).kinetic_kd.value == pytest.approx(
        allo.assess_binding_rates(slower).kinetic_kd.value
    )


def test_mutant_cycle_with_one_ligand_axis_and_missing_rate(model):
    first = replace(model, condition="A")
    second = replace(model, condition="B", ligand="mutant peptide")
    double = replace(
        model,
        condition="AB",
        ligand=second.ligand,
        association=allo.ThermodynamicQuantity(4e6, "L/(mol*s)", (4e6, 4e6)),
    )
    result = allo.assess_kinetic_mutant_cycle(model, first, second, double)
    assert result.association_log_ratio.value == pytest.approx(log(2))
    assert result.kd_log_ratio.value == pytest.approx(-log(2))
    incomplete = allo.assess_kinetic_mutant_cycle(
        model, first, second, replace(double, association=None)
    )
    assert incomplete.dissociation_log_ratio.value == 0
    assert incomplete.kd_log_ratio is None
    with pytest.raises(ValueError, match="complete mutation axis"):
        allo.assess_kinetic_mutant_cycle(
            model, first, second, replace(double, ligand="unmatched")
        )


@pytest.fixture
def examples(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))


def test_published_phase_and_screen_cases_and_constructed_delay_choice(examples):
    from replay_binding_kinetic_controls import run

    report = run()
    phases = report["psg"]["apparent_kd_micromolar_by_assignment"]
    assert phases["like_speed_phases"] == pytest.approx((0.23275862, 0.30357143))
    assert phases["crossed_phases"] == pytest.approx((0.02931034, 2.41071429))
    assert not report["psg"]["reported"]["equilibrium_context"][
        "same_temperature_as_rates"
    ]
    assert report["m2"]["agreement_count"] == 1
    assert report["m2"]["contradiction_count"] == 14
    assert (
        report["measurement_choice"]["plan"]["selected_measurement_id"] == "washout_5s"
    )


def test_pinned_workbook_reproduces_the_reported_coupling_cycles(examples):
    from replay_pdz3_kinetic_cycles import evaluate

    root = os.getenv("ALLOMT_MILESTONE_DATA")
    if root is None:
        pytest.skip("set ALLOMT_MILESTONE_DATA for the pinned workbook")
    path = Path(root) / "references/pdz3-cript/pnas.2007201117.sd01.xlsx"
    report = evaluate(path)
    assert report["summary"]["P-3"]["complete"] == 32
    assert report["summary"]["P-2"]["complete"] == 31
    assert [
        result["opposing_affinity_contributions_at_point"]
        for result in report["summary"].values()
    ] == [12, 10]
    assert (
        sum(
            value is not None
            for value in report["rate_derived_kd_checks_by_row"].values()
        )
        == 98
    )


def test_rate_credit_follows_executed_calculations(examples, model):
    from replay_binding_kinetic_controls import run

    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("Kinetic data and controls"), allo.attribution():
        report = run()
        bibliography = ackredit.get_attribution().report("bibtex")
    assert report["psg"]["attribution"]["status"] == "recorded"
    assert "10.1074/jbc.ra119.011050" in bibliography.lower()
    assert "10.1073/pnas.1612353113" in bibliography
    assert "1177728069" in bibliography
    assert "10.1371/journal.pcbi.1004771" not in bibliography
    with ackredit.session("single elementary assessment"), allo.attribution():
        outcome = allo.assess_binding_rates(model)
        bibliography = ackredit.get_attribution().report("bibtex")
    assert outcome.attribution["status"] == "recorded"
    assert "10.1385/1-59259-912-5:323" in bibliography
    assert "10.1073/pnas.1612353113" not in bibliography
