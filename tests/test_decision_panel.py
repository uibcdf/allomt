from dataclasses import replace

import pytest

from allomt import (
    AllostericCandidateEvidence,
    AllostericDesignObjective,
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    DesignDecisionExecutionFailure,
    DesignDecisionReference,
    FunctionalAssay,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalReadout,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    assess_functional_dose_profile,
    compare_state_populations,
    evaluate_design_decision_panel,
    select_allosteric_candidates,
)


@pytest.fixture
def objective():
    functional = FunctionalDesignObjective(
        "construct",
        "response",
        "probe",
        "preparation",
        "AU",
        "uM",
        (FunctionalDesignCriterion("intervention_at_fixed_probe", 1, 2, minimum=1),),
    )
    context = StatePopulationContext(
        "construct",
        "active",
        "declared active state",
        "preparation",
        probe="probe at 1.0 uM",
    )
    return AllostericDesignObjective(
        functional,
        ConformationalDesignObjective(
            context, (ConformationalDesignCriterion("dimensionless", minimum=0.125),)
        ),
    )


def _case(objective, name, expected, group="primary"):
    return DesignDecisionReference(
        name,
        group,
        "ligand",
        objective,
        expected,
        "reference result",
        "analytic criterion",
    )


def _report(objective, *, candidate="ligand", functional=3, population=0.5):
    profile = assess_functional_dose_profile(
        FunctionalAssay(
            "construct", "response", "probe", candidate, "preparation", "AU"
        ),
        observations=(
            FunctionalDoseReadout(1, 0, FunctionalReadout(1, "AU", "control", (1, 1))),
            FunctionalDoseReadout(
                1,
                2,
                FunctionalReadout(
                    functional, "AU", "treated", (functional, functional)
                ),
            ),
        ),
        dose_pairs=((1, 2),),
        concentration_unit="uM",
        neutral_margin=0,
    )
    design = None
    if population is not None:
        context = objective.conformational.context
        label = objective.modulator_label(candidate)
        shift = compare_state_populations(
            context,
            modulator=label,
            observations=(
                StatePopulation(
                    context,
                    None,
                    ThermodynamicQuantity(0.25, "dimensionless", (0.25, 0.25)),
                    "reference",
                ),
                StatePopulation(
                    context,
                    label,
                    ThermodynamicQuantity(
                        population, "dimensionless", (population, population)
                    ),
                    "treated",
                ),
            ),
        )
        design = assemble_conformational_design_evidence(shift)
    return select_allosteric_candidates(
        {candidate: AllostericCandidateEvidence(profile, design)}, objective=objective
    )


def test_panel_counts_outcomes_keeps_evidence_and_respects_denominators(objective):
    references = (
        _case(objective, "positive", "meets"),
        _case(objective, "negative", "fails"),
        _case(objective, "masked", "meets", group="controls"),
        _case(objective, "reference unknown", "unresolved", group="controls"),
        _case(objective, "omitted", "fails", group="controls"),
        _case(objective, "crash", "meets", group="controls"),
    )
    positive = _report(objective)
    failure = DesignDecisionExecutionFailure("inputs were unavailable")
    panel = evaluate_design_decision_panel(
        iter(references),
        reports={
            "positive": positive,
            "negative": _report(objective, population=0.25),
            "masked": _report(objective, population=None),
            "reference unknown": positive,
            "crash": failure,
        },
    )
    assert tuple(row.reference for row in panel.cases) == references
    assert panel.cases[0].decision is positive.decisions[0]
    assert panel.cases[4].joint == "not_run"
    assert panel.cases[5].joint == "execution_failed"
    assert panel.cases[5].failure is failure

    joint, baseline, paired = (
        panel.overall.joint,
        panel.overall.functional_only,
        panel.overall.paired,
    )
    assert joint.resolved_references == baseline.resolved_references == 5
    assert (
        joint.calls_on_resolved_references == 2
        and baseline.calls_on_resolved_references == 3
    )
    assert (joint.correct_calls, baseline.correct_calls) == (2, 2)
    assert joint.resolved_reference_coverage == 0.4
    assert joint.agreement_among_calls == 1
    assert baseline.resolved_reference_coverage == 0.6
    assert baseline.agreement_among_calls == pytest.approx(2 / 3)
    assert baseline.false_selections == 1
    assert joint.false_selections == baseline.false_rejections == 0
    assert joint.outcomes[2].meets == 1
    assert joint.outcomes[0].unresolved == 1
    assert joint.outcomes[0].execution_failed == 1
    assert joint.outcomes[1].not_run == 1
    assert paired.both_called == 2
    assert (paired.both_correct, paired.only_joint_correct) == (1, 1)
    assert (
        paired.only_joint_called,
        paired.only_functional_called,
        paired.neither_called,
    ) == (0, 1, 2)
    assert panel.groups["controls"].joint.resolved_references == 3
    assert panel.groups["primary"].joint.resolved_reference_coverage == 1


def test_error_in_a_definite_call_is_not_an_abstention(objective):
    reference = _case(objective, "both incorrect", "meets")
    panel = evaluate_design_decision_panel(
        (reference,), reports={reference.case_id: _report(objective, functional=1)}
    )
    assert (
        panel.overall.joint.false_rejections
        == panel.overall.functional_only.false_rejections
        == 1
    )
    assert panel.overall.joint.agreement_among_calls == 0
    assert panel.overall.paired.both_incorrect == 1


def test_empty_correctness_denominators_are_explicit(objective):
    unresolved_reference = _case(objective, "unknown", "unresolved")
    omitted = _case(objective, "omitted", "meets", group="controls")
    panel = evaluate_design_decision_panel((unresolved_reference, omitted), reports={})
    assert panel.overall.joint.agreement_among_calls is None
    assert panel.overall.joint.resolved_reference_coverage == 0
    assert panel.groups["primary"].joint.resolved_reference_coverage is None
    assert panel.overall.paired.neither_called == 1


def test_panel_requires_frozen_case_and_candidate_identity(objective):
    reference = _case(objective, "known", "meets")
    correct = _report(objective)
    different = replace(objective.functional.criteria[0], intervention_concentration=3)
    different_objective = replace(
        objective, functional=replace(objective.functional, criteria=(different,))
    )
    with pytest.raises(ValueError, match="frozen design objective"):
        evaluate_design_decision_panel(
            (reference,),
            reports={"known": replace(correct, objective=different_objective)},
        )
    with pytest.raises(ValueError, match="declared candidate once"):
        evaluate_design_decision_panel(
            (reference,),
            reports={"known": _report(objective, candidate="different ligand")},
        )
    with pytest.raises(ValueError, match="declared candidate once"):
        evaluate_design_decision_panel(
            (reference,),
            reports={"known": replace(correct, decisions=correct.decisions * 2)},
        )
    with pytest.raises(ValueError, match="declared reference case IDs"):
        evaluate_design_decision_panel((reference,), reports={"unknown": correct})
    with pytest.raises(ValueError, match="IDs must be unique"):
        evaluate_design_decision_panel((reference, reference), reports={})
    with pytest.raises(ValueError, match="at least one reference"):
        evaluate_design_decision_panel((), reports={})
