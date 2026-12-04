from dataclasses import replace
from pathlib import Path
from runpy import run_path

import pytest

from allomt import (
    AssemblyActivityModel,
    AssemblyDistribution,
    AssemblyDistributionContext,
    AssemblyFraction,
    AssemblyFunctionalContext,
    AssemblyFunctionalContrast,
    AssemblyState,
    FunctionalChange,
    FunctionalReadout,
    ThermodynamicQuantity,
    assess_assembly_function,
    compare_assembly_distributions,
)

UNIT = "1/s"
STATES = (
    AssemblyState("free", (("target", 1),)),
    AssemblyState("dimer", (("target", 2),)),
)
CONDITIONS = "matched target pool, substrate and solvent"
EXPOSURES = ("modulator at 5 micromolar",)
ASSAY = AssemblyFunctionalContext(
    "target",
    CONDITIONS,
    "rate per target subunit",
    UNIT,
    "subunit_fraction",
    "total target subunit pool",
)
CONTEXT = AssemblyDistributionContext(
    ASSAY.target,
    STATES,
    ASSAY.conditions,
    ASSAY.basis,
    ASSAY.normalization,
)


def _reading(value, width=0.125):
    return FunctionalReadout(
        value,
        UNIT,
        "analytic",
        None if width is None else (value - width, value + width),
    )


def _distribution(value, exposures, *, half_width=0.03125):
    return AssemblyDistribution(
        CONTEXT,
        exposures,
        tuple(
            AssemblyFraction(
                state.assembly_id,
                ThermodynamicQuantity(
                    point, "dimensionless", (point - half_width, point + half_width)
                ),
            )
            for state, point in zip(STATES, (1 - value, value), strict=True)
        ),
        "analytic",
    )


@pytest.fixture
def evidence():
    reference = _distribution(0.25, ())
    treated = _distribution(0.75, EXPOSURES)
    observed = AssemblyFunctionalContrast(
        ASSAY, (), EXPOSURES, _reading(4), _reading(8)
    )
    model = AssemblyActivityModel(
        ASSAY, ((STATES[0], _reading(2, 0)), (STATES[1], _reading(10, 0)))
    )
    return compare_assembly_distributions(reference, treated), observed, model


@pytest.mark.parametrize(
    ("treated", "status", "bounds"),
    [
        (8, "within_margin", (-0.75, 0.75)),
        (10.5, "outside_margin", (1.75, 3.25)),
        (9, "unresolved", (0.25, 1.75)),
    ],
)
def test_matched_mixture_prediction_and_residual(evidence, treated, status, bounds):
    assembly, observed, model = evidence
    report = assess_assembly_function(
        assembly,
        observed=replace(observed, treated=_reading(treated)),
        model=model,
        residual_margin=1,
    )
    assert report.predicted_change == FunctionalChange(4, UNIT, (3.5, 4.5))
    assert report.status == status
    assert report.residual.bounds == bounds
    assert report.functional_match.status == report.model_match.status == "compatible"


def test_incompatible_functional_conditions_keep_the_independent_prediction(evidence):
    assembly, observed, model = evidence
    shifted = replace(
        observed,
        context=replace(
            observed.context, conditions="other preparation", endpoint="other rate"
        ),
        treated_exposures=("other modulator",),
    )
    report = assess_assembly_function(assembly, observed=shifted, model=model)
    assert report.functional_match.mismatches == (
        "conditions",
        "treated_exposures",
        "endpoint",
    )
    assert report.status == "incompatible"
    assert report.observed_change.value == report.predicted_change.value == 4
    assert report.residual is None


def test_signal_and_missing_distributions_withhold_a_quantitative_model(evidence):
    assembly, observed, model = evidence
    signal = replace(CONTEXT, basis="signal_fraction", normalization="ion intensity")
    with_signal = compare_assembly_distributions(
        replace(assembly.reference, context=signal),
        replace(assembly.treated, context=signal),
    )
    report = assess_assembly_function(with_signal, observed=observed, model=model)
    assert report.functional_match.status == "compatible"
    assert report.model_match.mismatches == ("basis", "normalization")
    assert report.predicted_change is report.residual is None
    partial = compare_assembly_distributions(
        replace(assembly.reference, fractions=assembly.reference.fractions[:1]),
        assembly.treated,
    )
    incomplete = assess_assembly_function(partial, observed=observed, model=model)
    assert incomplete.model_match.missing == ("complete_distributions",)
    assert incomplete.status == "unresolved"


def test_activity_with_missing_bounds_retains_an_unresolved_residual(evidence):
    assembly, observed, model = evidence
    changed = replace(
        model, activities=(model.activities[0], (STATES[1], _reading(10, None)))
    )
    report = assess_assembly_function(assembly, observed=observed, model=changed)
    assert report.predicted_change == FunctionalChange(4, UNIT, None)
    assert report.residual == FunctionalChange(0, UNIT, None)
    assert report.status == "unresolved"
    missing = assess_assembly_function(
        assembly,
        observed=observed,
        model=replace(model, activities=model.activities[:1]),
    )
    assert missing.model_match.missing == ("activity:dimer",)


def test_uniform_activities_or_exactly_zero_shifts_produce_a_fixed_zero(evidence):
    assembly, _, model = evidence
    uniform = replace(
        model, activities=tuple((state, _reading(10, 0)) for state in STATES)
    )
    prediction = assess_assembly_function(assembly, model=uniform).predicted_change
    assert prediction == FunctionalChange(0, UNIT, (0, 0))
    stable = compare_assembly_distributions(
        _distribution(0.25, (), half_width=0),
        _distribution(0.25, EXPOSURES, half_width=0),
    )
    without_rates = assess_assembly_function(
        stable, model=replace(model, activities=())
    )
    assert without_rates.predicted_change == prediction


def test_activity_and_weight_bounds_contribute_to_the_same_prediction(evidence):
    assembly, _, model = evidence
    uncertain_activity = replace(
        model,
        activities=tuple(
            (state, _reading(rate.value, 0.5)) for state, rate in model.activities
        ),
    )
    report = assess_assembly_function(assembly, model=uncertain_activity)
    assert report.predicted_change == FunctionalChange(4, UNIT, (3.0625, 5.0625))


def test_pkm2_replay_retains_the_reported_kinetic_contrast_and_assay_mismatches(
    monkeypatch,
):
    script = (
        Path(__file__).resolve().parents[1]
        / "examples/replay_pkm2_assembly_function.py"
    )
    monkeypatch.syspath_prepend(str(script.parent))
    output = run_path(str(script))["run"]()
    pkm2 = output["pkm2"]
    assert pkm2["assembly"]["total_variation"]["value"] == 0
    assert pkm2["observed_change"]["value"] == pytest.approx(-134.4)
    assert pkm2["observed_change"]["bounds"] == pytest.approx((-166.4, -102.4))
    assert pkm2["status"] == "incompatible"
    assert pkm2["functional_match"]["mismatches"] == (
        "conditions",
        "reference_exposures",
        "treated_exposures",
    )
    assert pkm2["residual"] is None
    assert {key: row["status"] for key, row in output["analytic"].items()} == {
        key: key for key in ("within_margin", "outside_margin", "unresolved")
    }
