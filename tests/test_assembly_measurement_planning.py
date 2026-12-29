from dataclasses import replace
from pathlib import Path
from runpy import run_path

import pytest

from allomt import (
    AssemblyActivityModel,
    AssemblyDesignCandidate,
    AssemblyDesignCriterion,
    AssemblyDesignObjective,
    AssemblyDistribution,
    AssemblyDistributionContext,
    AssemblyFraction,
    AssemblyFunctionalContext,
    AssemblyFunctionalContrast,
    AssemblyMeasurementExposure,
    AssemblyMeasurementRequest,
    AssemblyState,
    FunctionalReadout,
    MeasurementProposal,
    ThermodynamicQuantity,
    assess_assembly_function,
    compare_assembly_distributions,
    identify_measurement_gaps,
    plan_measurements,
    select_assembly_candidates,
)

ARMS = ("reference", "treated")
LOW = "ligand at 1 micromolar"
HIGH = "ligand at 2 micromolar"
BACKGROUND = "probe at fixed level"
UNIT = "dimensionless"
MONOMER = AssemblyState("monomer", (("target", 1),))
DIMER = AssemblyState("dimer", (("target", 2),))
CONTEXT = AssemblyDistributionContext(
    "target", (MONOMER, DIMER), "matched samples", "subunit_fraction", "all subunits"
)
FUNCTION = AssemblyFunctionalContext(
    CONTEXT.target,
    CONTEXT.conditions,
    "turnover",
    "1/s",
    CONTEXT.basis,
    CONTEXT.normalization,
)
FUNCTIONAL_CRITERION = AssemblyDesignCriterion("observed_change", "1/s", minimum=0)


def _distribution(exposures, dimer, bounds):
    complement = None if bounds is None else (1 - bounds[1], 1 - bounds[0])
    return AssemblyDistribution(
        CONTEXT,
        exposures,
        (
            AssemblyFraction(
                "monomer", ThermodynamicQuantity(1 - dimer, UNIT, complement)
            ),
            AssemblyFraction("dimer", ThermodynamicQuantity(dimer, UNIT, bounds)),
        ),
        "analytic distribution",
    )


def _function(value, bounds):
    return FunctionalReadout(value, "1/s", "analytic functional readout", bounds)


def test_assembly_decisions_require_order_even_before_matching_evidence():
    history = {BACKGROUND, LOW}
    with pytest.raises(TypeError, match="ordered"):
        AssemblyFunctionalContrast(FUNCTION, (), history, None, None)
    with pytest.raises(TypeError, match="ordered"):
        AssemblyDesignObjective(CONTEXT, history, (FUNCTIONAL_CRITERION,), FUNCTION)
    with pytest.raises(TypeError, match="ordered"):
        AssemblyDesignCandidate("ligand", history)
    with pytest.raises(TypeError, match="ordered"):
        AssemblyMeasurementExposure("ligand", history, (HIGH,))


def test_assembly_gaps_preserve_exact_histories_when_one_compound_recurs():
    base = _distribution((BACKGROUND,), 0.25, (0.25, 0.25))
    histories = ((BACKGROUND, LOW), (BACKGROUND, HIGH), (HIGH, BACKGROUND))
    objective = AssemblyDesignObjective(
        CONTEXT, base.exposures, (FUNCTIONAL_CRITERION,), FUNCTION
    )
    selection = select_assembly_candidates(
        objective,
        candidates=(
            AssemblyDesignCandidate(
                "ligand",
                history,
                compare_assembly_distributions(
                    base, _distribution(history, 0.75, (0.75, 0.75))
                ),
            )
            for history in histories
        ),
    )
    gaps = identify_measurement_gaps(selection)
    assert tuple(gap.exposure for gap in gaps) == tuple(
        AssemblyMeasurementExposure("ligand", base.exposures, history)
        for history in histories
    )
    assert all(
        gap.requests == (AssemblyMeasurementRequest("functional_readout", ARMS),)
        for gap in gaps
    )
    shared = MeasurementProposal(
        "shared", "Measure two matched contrasts", 1, "slot", gaps[:2]
    )
    plan = plan_measurements(selection, proposals=(shared,), budget=1, cost_unit="slot")
    outcome = plan.assess_outcomes({gaps[0]: "meets", gaps[1]: "fails"})
    assert tuple(outcome.values()) == ("meets", "fails", "unresolved")


def test_plan_recovers_only_the_functional_arm_at_the_wrong_exposure():
    comparison = compare_assembly_distributions(
        _distribution((), 0.25, (0.25, 0.25)), _distribution((LOW,), 0.75, (0.75, 0.75))
    )
    contrast = AssemblyFunctionalContrast(
        FUNCTION, (), (HIGH,), _function(4, (4, 4)), _function(5, (4.875, 5.125))
    )
    report = assess_assembly_function(comparison, observed=contrast)
    objective = AssemblyDesignObjective(CONTEXT, (), (FUNCTIONAL_CRITERION,), FUNCTION)
    (gap,) = identify_measurement_gaps(
        select_assembly_candidates(
            objective, candidates=(AssemblyDesignCandidate("ligand", (LOW,), report),)
        )
    )
    assert gap.reason == "incompatible_functional_exposure"
    assert dict(gap.matches)["functional"].mismatches == ("treated_exposures",)
    assert gap.requests == (
        AssemblyMeasurementRequest("functional_readout", ("treated",)),
    )


def test_residual_requests_missing_distribution_activity_and_function_independently():
    base = _distribution((), 0.25, (0.25, 0.25))
    comparison = compare_assembly_distributions(
        replace(base, fractions=base.fractions[:1]),
        _distribution((LOW,), 0.75, (0.75, 0.75)),
    )
    contrast = AssemblyFunctionalContrast(
        FUNCTION, (), (LOW,), _function(4, (4, 4)), _function(5, None)
    )
    model = AssemblyActivityModel(FUNCTION, ((MONOMER, _function(2, (2, 2))),))
    evidence = assess_assembly_function(comparison, observed=contrast, model=model)
    objective = AssemblyDesignObjective(
        CONTEXT, (), (AssemblyDesignCriterion("residual", "1/s", maximum=1),), FUNCTION
    )
    (gap,) = identify_measurement_gaps(
        select_assembly_candidates(
            objective, candidates=(AssemblyDesignCandidate("ligand", (LOW,), evidence),)
        )
    )
    assert gap.reason == "missing_model_residual"
    assert gap.requests == (
        AssemblyMeasurementRequest("assembly_distribution", ("reference",)),
        AssemblyMeasurementRequest("assembly_activity", assembly_ids=("dimer",)),
        AssemblyMeasurementRequest("functional_readout", ("treated",)),
    )


def test_uncertainty_and_partial_assembly_requests_keep_the_declared_state_and_arm():
    reference = _distribution((), 0.25, (0.25, 0.25))
    treated = _distribution((LOW,), 0.5, (0.375, 0.625))
    comparison = compare_assembly_distributions(reference, treated)
    objective = AssemblyDesignObjective(
        CONTEXT,
        (),
        (
            AssemblyDesignCriterion("fraction", UNIT, minimum=0.5, assembly_id="dimer"),
            AssemblyDesignCriterion("shift", UNIT, minimum=0.25, assembly_id="dimer"),
        ),
    )
    report = select_assembly_candidates(
        objective,
        candidates=(
            AssemblyDesignCandidate("bounded", (LOW,), comparison),
            AssemblyDesignCandidate(
                "point",
                (HIGH,),
                compare_assembly_distributions(
                    reference, _distribution((HIGH,), 0.5, None)
                ),
            ),
        ),
    )
    gaps = identify_measurement_gaps(report)
    assert [gap.reason for gap in gaps] == [
        "overlaps_required_range",
        "overlaps_required_range",
        "missing_bounds",
        "missing_bounds",
    ]
    assert all(
        gap.requests
        == (AssemblyMeasurementRequest("assembly_fraction", ("treated",), ("dimer",)),)
        for gap in gaps
    )


def test_zero_redistribution_still_needs_a_compatible_model_declaration():
    comparison = compare_assembly_distributions(
        _distribution((), 0.25, (0.25, 0.25)), _distribution((LOW,), 0.25, (0.25, 0.25))
    )
    contrast = AssemblyFunctionalContrast(
        FUNCTION, (), (LOW,), _function(4, (4, 4)), _function(4, (4, 4))
    )
    evidence = assess_assembly_function(comparison, observed=contrast)
    objective = AssemblyDesignObjective(
        CONTEXT, (), (AssemblyDesignCriterion("residual", "1/s", maximum=1),), FUNCTION
    )
    (gap,) = identify_measurement_gaps(
        select_assembly_candidates(
            objective, candidates=(AssemblyDesignCandidate("ligand", (LOW,), evidence),)
        )
    )
    assert gap.requests == (AssemblyMeasurementRequest("assembly_activity"),)


def test_pkm2_plan_prioritizes_a_complete_decision_and_replays_analytic_outcomes(
    monkeypatch,
):
    script = (
        Path(__file__).resolve().parents[1]
        / "examples/replay_pkm2_measurement_planning.py"
    )
    monkeypatch.syspath_prepend(str(script.parent))
    result = run_path(str(script))["run"]()
    assert result["selection_status"]["nahs"] == "fails"
    assert {row["exposure"]["candidate_id"] for row in result["gaps"]} == {
        "fbp",
        "fbp_nahs",
    }
    first, second, third = result["plans"]
    assert first["selected"] == ["fbp_matched_activity"]
    assert second["exposures"][1]["remaining"] == ["observed_change"]
    assert all(row["confirmation_covered"] for row in third["exposures"])
    assert all(
        name == outcome["preview"] == outcome["reselected_status"]
        for name, outcome in result["analytic_function"].items()
    )
    assert result["analytic_function"]["meets"]["selected"] == ["fbp"]
