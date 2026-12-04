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
    AssemblyState,
    FunctionalReadout,
    ThermodynamicQuantity,
    assess_assembly_function,
    compare_assembly_distributions,
    select_assembly_candidates,
)

UNIT = "dimensionless"
DIMER = AssemblyState("dimer", (("target", 2),))
MONOMER = AssemblyState("monomer", (("target", 1),))
CONTEXT = AssemblyDistributionContext(
    "target",
    (MONOMER, DIMER),
    "matched samples",
    "subunit_fraction",
    "all target subunits",
)
FUNCTION = AssemblyFunctionalContext(
    CONTEXT.target,
    CONTEXT.conditions,
    "turnover per subunit",
    "1/s",
    CONTEXT.basis,
    CONTEXT.normalization,
)
AT_LOW = ("ligand at 1 micromolar",)
AT_HIGH = ("ligand at 2 micromolar",)
CRITERIA = (
    AssemblyDesignCriterion("fraction", UNIT, minimum=0.625, assembly_id="dimer"),
    AssemblyDesignCriterion("shift", UNIT, minimum=0.25, assembly_id="dimer"),
)


def _distribution(exposures, value, *, context=CONTEXT, width=0.03125):
    fractions = tuple(
        AssemblyFraction(
            state.assembly_id,
            ThermodynamicQuantity(
                point, UNIT, None if width is None else (point - width, point + width)
            ),
        )
        for state, point in ((MONOMER, 1 - value), (DIMER, value))
    )
    return AssemblyDistribution(context, exposures, fractions, "analytic input")


def _evidence(exposures, fraction=0.75):
    return compare_assembly_distributions(
        _distribution((), 0.25), _distribution(exposures, fraction)
    )


def _observed(*, context=FUNCTION, treated_exposures=AT_LOW, treated=8):
    return AssemblyFunctionalContrast(
        context,
        (),
        treated_exposures,
        FunctionalReadout(4, "1/s", "analytic", (3.875, 4.125)),
        FunctionalReadout(
            treated, "1/s", "analytic", (treated - 0.125, treated + 0.125)
        ),
    )


def _model():
    return AssemblyActivityModel(
        FUNCTION,
        (
            (MONOMER, FunctionalReadout(2, "1/s", "analytic", (2, 2))),
            (DIMER, FunctionalReadout(10, "1/s", "analytic", (10, 10))),
        ),
    )


def test_exact_exposures_stay_distinct_and_wrong_order_or_level_is_unresolved():
    low = _evidence(AT_LOW)
    high = _evidence(AT_HIGH)
    candidates = (
        AssemblyDesignCandidate("compound", AT_LOW, low),
        AssemblyDesignCandidate("compound", AT_HIGH, high),
        AssemblyDesignCandidate("wrong level", AT_HIGH, low),
        AssemblyDesignCandidate(
            "wrong order", (*AT_HIGH, *AT_LOW), _evidence((*AT_LOW, *AT_HIGH))
        ),
    )
    objective = AssemblyDesignObjective(CONTEXT, (), CRITERIA)
    selection = select_assembly_candidates(objective, candidates=candidates)
    assert selection.selected == candidates[:2]
    assert [row.status for row in selection.decisions] == [
        "meets",
        "meets",
        "unresolved",
        "unresolved",
    ]
    assert all(
        row.evidence_match.mismatches == ("treated_exposures",)
        for row in selection.decisions[2:]
    )
    with pytest.raises(ValueError, match="distinct"):
        select_assembly_candidates(objective, candidates=(candidates[0], candidates[0]))


def test_fraction_criterion_retains_state_and_total_variation_requires_complete_distribution():
    report = _evidence(AT_LOW)
    partial = compare_assembly_distributions(
        replace(report.reference, fractions=report.reference.fractions[1:]),
        replace(report.treated, fractions=report.treated.fractions[1:]),
    )
    objective = AssemblyDesignObjective(
        CONTEXT,
        (),
        (
            *CRITERIA,
            AssemblyDesignCriterion("total_variation", UNIT, maximum=0.6),
        ),
    )
    result, exact = select_assembly_candidates(
        objective,
        candidates=(
            AssemblyDesignCandidate("partial", AT_LOW, partial),
            AssemblyDesignCandidate("complete", AT_LOW, report),
        ),
    ).decisions
    assert [row.status for row in result.criteria] == ["meets", "meets", "unresolved"]
    assert result.criteria[-1].reason == "incomplete_assembly_distribution"
    assert exact.status == "meets"


def test_a_passing_interval_on_an_incompatible_normalization_cannot_qualify():
    report = _evidence(AT_LOW)
    other = replace(CONTEXT, normalization="another denominator")
    comparison = compare_assembly_distributions(
        replace(report.reference, context=other),
        replace(report.treated, context=other),
    )
    objective = AssemblyDesignObjective(CONTEXT, (), CRITERIA)
    candidate = AssemblyDesignCandidate("wrong normalization", AT_LOW, comparison)
    result = select_assembly_candidates(objective, candidates=(candidate,))
    assert result.selected == ()
    assert result.decisions[0].evidence_match.mismatches == ("assembly_context",)
    assert result.decisions[0].status == "unresolved"


def test_joint_function_and_residual_are_independent_requirements():
    assembly = _evidence(AT_LOW)
    with_model = assess_assembly_function(
        assembly, observed=_observed(), model=_model()
    )
    outside = assess_assembly_function(
        assembly, observed=_observed(treated=10.5), model=_model()
    )
    without_model = assess_assembly_function(assembly, observed=_observed())
    objective = AssemblyDesignObjective(
        CONTEXT,
        (),
        (
            *CRITERIA,
            AssemblyDesignCriterion("observed_change", "1/s", minimum=3.5),
            AssemblyDesignCriterion("residual", "1/s", minimum=-1, maximum=1),
        ),
        FUNCTION,
    )
    reports = (with_model, outside, without_model)
    selection = select_assembly_candidates(
        objective,
        candidates=(
            AssemblyDesignCandidate(f"case {index}", AT_LOW, report)
            for index, report in enumerate(reports)
        ),
    )
    assert [row.status for row in selection.decisions] == [
        "meets",
        "fails",
        "unresolved",
    ]
    assert all(
        decision.criteria[-2].status == "meets" for decision in selection.decisions
    )
    assert selection.decisions[-1].criteria[-1].reason == "missing_model_residual"
    assert selection.selected[0].evidence is with_model


def test_observed_function_gate_ignores_optional_model_mismatch_but_checks_exposure():
    assembly = _evidence(AT_LOW)
    model = replace(_model(), context=replace(FUNCTION, endpoint="different endpoint"))
    otherwise_matched = assess_assembly_function(
        assembly, observed=_observed(), model=model
    )
    wrong_exposure = assess_assembly_function(
        assembly, observed=_observed(treated_exposures=AT_HIGH)
    )
    objective = AssemblyDesignObjective(
        CONTEXT,
        (),
        (*CRITERIA, AssemblyDesignCriterion("observed_change", "1/s", minimum=3.5)),
        FUNCTION,
    )
    result = select_assembly_candidates(
        objective,
        candidates=(
            AssemblyDesignCandidate("function", AT_LOW, otherwise_matched),
            AssemblyDesignCandidate("incompatible", AT_LOW, wrong_exposure),
        ),
    )
    assert result.decisions[0].status == "meets"
    assert result.decisions[1].criteria[-1].reason == "incompatible_functional_exposure"
    assert result.decisions[1].status == "unresolved"


def test_missing_uncertainty_and_definite_failure_have_distinct_outcomes():
    point_only = compare_assembly_distributions(
        _distribution((), 0.25), _distribution(AT_LOW, 0.75, width=None)
    )
    objective = AssemblyDesignObjective(
        CONTEXT,
        (),
        (*CRITERIA, AssemblyDesignCriterion("observed_change", "1/s", minimum=3.5)),
        FUNCTION,
    )
    missing, point, fail = select_assembly_candidates(
        objective,
        candidates=(
            AssemblyDesignCandidate("missing", AT_LOW),
            AssemblyDesignCandidate("point", AT_LOW, point_only),
            AssemblyDesignCandidate("definite failure", AT_LOW, _evidence(AT_LOW, 0.5)),
        ),
    ).decisions
    assert missing.evidence_match.status == "missing"
    assert point.criteria[0].reason == "missing_bounds"
    assert fail.criteria[-1].reason == "missing_functional_evidence"
    assert fail.status == "fails"


def test_objective_rejects_undeclared_assembly_and_nonphysical_residuals():
    with pytest.raises(ValueError, match="declared in the objective"):
        AssemblyDesignObjective(
            CONTEXT,
            (),
            (
                AssemblyDesignCriterion(
                    "fraction", UNIT, minimum=0.2, assembly_id="unknown"
                ),
            ),
        )
    with pytest.raises(ValueError, match="common physical fraction basis"):
        AssemblyDesignObjective(
            replace(CONTEXT, basis="signal_fraction"),
            (),
            (AssemblyDesignCriterion("residual", "1/s", maximum=1),),
            FUNCTION,
        )


def test_pkm2_source_workbook_replay_only_selects_fbp_for_the_assembly_objective():
    script = (
        Path(__file__).resolve().parents[1]
        / "examples/replay_pkm2_assembly_selection.py"
    )
    replay = run_path(str(script))["run"]()
    assembly = replay["assembly_only"]
    assert [row["candidate_id"] for row in assembly["selected"]] == ["fbp"]
    assert [row["status"] for row in assembly["decisions"]] == [
        "meets",
        "fails",
        "unresolved",
    ]
    assert assembly["decisions"][0]["criteria"][0]["estimate"][
        "value"
    ] == pytest.approx(0.9009, abs=0.0001)
    assert replay["joint"]["selected"] == []
    assert (
        replay["joint"]["decisions"][0]["criteria"][-1]["reason"]
        == "missing_functional_evidence"
    )
