from dataclasses import replace
from itertools import combinations

import pytest

from allomt import (
    AllostericCandidateEvidence,
    AllostericDesignObjective,
    AllostericDoseObjective,
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    FixedProbeDoseProfile,
    FixedProbeResponseObjective,
    FunctionalAssay,
    FunctionalContext,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalReadout,
    FunctionalSelectivityCriterion,
    MeasurementProposal,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    assess_functional_dose_profile,
    compare_state_populations,
    identify_measurement_gaps,
    plan_measurements,
    select_allosteric_candidates,
    select_allosteric_doses,
)


def _fixed_goal(target):
    return FixedProbeResponseObjective(
        target, "signal", "fixed EC20 probe", "context", "AU", minimum=1
    )


def _readout(value, bounds):
    return FunctionalReadout(value, "AU", "source", bounds)


def _fixed_profile(goal, compound, values, unit="uM"):
    return FixedProbeDoseProfile(
        FunctionalAssay(
            goal.target, goal.endpoint, goal.probe, compound, goal.conditions, goal.unit
        ),
        unit,
        {dose: _readout(value, bounds) for dose, (value, bounds) in values.items()},
    )


def _proposal(name, cost, *gaps, unit="slots"):
    return MeasurementProposal(name, name, cost, unit, gaps)


@pytest.fixture
def study():
    target, comparison = (
        _fixed_goal("target receptor"),
        _fixed_goal("comparator receptor"),
    )
    objective = AllostericDoseObjective(
        "target", (3, 10, 20), "uM", {"target": target, "comparator": comparison}
    )
    primary = _fixed_profile(target, "ligand", {3: (2, (1.5, 2.5)), 20: (0, (0, 0.5))})
    secondary = _fixed_profile(comparison, "ligand", {10: (2, None)})
    return select_allosteric_doses(
        {"ligand": {"target": primary, "comparator": secondary}}, objective=objective
    )


def test_gaps_preserve_exact_exposure_and_unresolved_reason(study):
    comparator_3, target_10, comparator_10 = identify_measurement_gaps(study)
    assert (
        comparator_3.exposure.candidate_id,
        comparator_3.exposure.concentration,
        comparator_3.exposure.concentration_unit,
    ) == ("ligand", 3, "uM")
    assert comparator_3.objective.target == "comparator receptor"
    assert comparator_3.objective.probe == "fixed EC20 probe"
    assert comparator_3.reason == "missing_concentration"
    assert target_10.reason == "missing_concentration"
    assert comparator_10.reason == "missing_bounds"
    assert comparator_10.observation == _readout(2, None)


def test_exact_budget_prefers_complete_coverage_and_charges_shared_measurements_once(
    study,
):
    comparator_3, target_10, comparator_10 = identify_measurement_gaps(study)
    proposals = (
        _proposal("isolated 10", 1, target_10),
        _proposal("comparison plate", 2, comparator_3, comparator_10),
        _proposal("standalone 3", 2, comparator_3),
    )
    incomplete = plan_measurements(
        study, proposals=proposals, budget=1, cost_unit="slots"
    )
    assert incomplete.selected == proposals[:1]
    assert incomplete.exposures[1].rejection_covered
    assert not incomplete.exposures[1].confirmation_covered
    assert (
        incomplete.assess_outcomes({target_10: "fails"})[target_10.exposure] == "fails"
    )
    assert (
        incomplete.assess_outcomes({target_10: "meets"})[target_10.exposure]
        == "unresolved"
    )

    one_complete = plan_measurements(
        study, proposals=proposals, budget=2, cost_unit="slots"
    )
    assert one_complete.selected == (proposals[1],)
    assert one_complete.exposures[0].confirmation_covered
    assert one_complete.exposures[1].remaining == (target_10,)

    both_complete = plan_measurements(
        study, proposals=proposals, budget=3, cost_unit="slots"
    )
    assert both_complete.selected == proposals[:2]
    assert both_complete.cost == 3
    assert all(row.confirmation_covered for row in both_complete.exposures)
    assert both_complete.assess_outcomes(
        {comparator_3: "meets", target_10: "meets", comparator_10: "meets"}
    ) == {comparator_3.exposure: "meets", target_10.exposure: "meets"}
    assert (
        both_complete.assess_outcomes(
            {target_10: "meets", comparator_10: "unresolved"}
        )[target_10.exposure]
        == "unresolved"
    )


def test_prefers_complete_decision_to_more_partial_gaps(study):
    comparator_3, target_10, comparator_10 = identify_measurement_gaps(study)
    primary = study.objective.contexts["target"]
    second_study = select_allosteric_doses(
        {"ligand": study.candidates[0].profiles, "other ligand": {}},
        objective=study.objective,
    )
    other_gap = next(
        gap
        for gap in identify_measurement_gaps(second_study)
        if gap.exposure.candidate_id == "other ligand" and gap.objective == primary
    )
    partial = _proposal("many partial", 1, target_10, other_gap)
    complete = _proposal("one complete", 1, comparator_3)
    plan = plan_measurements(
        second_study, proposals=(partial, complete), budget=1, cost_unit="slots"
    )
    assert plan.selected == (complete,)
    assert plan.exposures[1].remaining == (target_10, comparator_10)


def test_decimal_budget_and_ties(study):
    gap_3, target_10, comparator_10 = identify_measurement_gaps(study)
    proposals = (
        _proposal("first", 0.1, gap_3),
        _proposal("both at 10", 0.2, target_10, comparator_10),
        _proposal("same coverage later", 0.2, target_10, comparator_10),
    )
    plan = plan_measurements(study, proposals=proposals, budget=0.3, cost_unit="slots")
    assert plan.selected == proposals[:2]
    assert plan.cost == 0.3
    empty = plan_measurements(study, proposals=(), budget=0, cost_unit="slots")
    assert empty.selected == ()
    assert all(row.remaining for row in empty.exposures)
    assert set(empty.assess_outcomes({}).values()) == {"unresolved"}


def test_portfolio_matches_independent_exhaustive_score(study):
    first, second, third = identify_measurement_gaps(study)
    proposals = (
        _proposal("a", 2, first, second),
        _proposal("b", 3, second, third),
        _proposal("c", 1, first),
        _proposal("d", 1, third),
        _proposal("e", 0, second),
    )
    groups = ({first}, {second, third})
    for budget in range(6):

        def score(indices):
            covered = {gap for index in indices for gap in proposals[index].gaps}
            return (
                -sum(group <= covered for group in groups),
                -len(covered),
                sum(proposals[index].cost for index in indices),
                len(indices),
                indices,
            )

        combinations_within_budget = [
            indices
            for size in range(len(proposals) + 1)
            for indices in combinations(range(len(proposals)), size)
            if sum(proposals[index].cost for index in indices) <= budget
        ]
        expected = tuple(
            proposals[index] for index in min(combinations_within_budget, key=score)
        )
        report = plan_measurements(
            study, proposals=proposals, budget=budget, cost_unit="slots"
        )
        assert report.selected == expected


def _functional_goal(target, maximum=None):
    return FunctionalDesignObjective(
        target,
        "signal",
        "probe",
        "assay",
        "AU",
        "uM",
        (
            FunctionalDesignCriterion(
                "modulation",
                1,
                10,
                minimum=1 if maximum is None else None,
                maximum=maximum,
            ),
        ),
    )


def _state_goal(target):
    return ConformationalDesignObjective(
        StatePopulationContext(
            target, "active", "assigned by probe", "assay", probe="probe at 1.0 uM"
        ),
        (ConformationalDesignCriterion("dimensionless", minimum=0.10),),
    )


def _profile(goal, target, readings):
    return assess_functional_dose_profile(
        FunctionalAssay(target, "signal", "probe", "ligand", "assay", "AU"),
        observations=tuple(
            FunctionalDoseReadout(probe, modulator, _readout(value, (value, value)))
            for (probe, modulator), value in readings.items()
        ),
        dose_pairs=((1, 10),),
        concentration_unit=goal.concentration_unit,
        neutral_margin=0,
    )


def test_joint_gaps_require_compatible_function_and_population():
    functional = _functional_goal("target")
    state = _state_goal("target")
    objective = AllostericDesignObjective(functional, state)
    label = objective.modulator_label("ligand")
    shift = compare_state_populations(
        state.context,
        modulator=label,
        observations=(
            StatePopulation(
                state.context,
                None,
                ThermodynamicQuantity(0.3, "dimensionless", (0.3, 0.3)),
                "reference",
            ),
            StatePopulation(
                state.context,
                label,
                ThermodynamicQuantity(0.4, "dimensionless", (0.35, 0.5)),
                "treated",
            ),
        ),
    )
    selection = select_allosteric_candidates(
        {
            "ligand": AllostericCandidateEvidence(
                _profile(
                    functional,
                    "other target",
                    {(0, 0): 0, (1, 0): 1, (0, 10): 0, (1, 10): 3},
                ),
                assemble_conformational_design_evidence(shift),
            )
        },
        objective=objective,
    )
    functional_gap, state_gap = identify_measurement_gaps(selection)
    assert functional_gap.reason == "incompatible_evidence"
    assert functional_gap.matches[0][1].mismatches == ("target",)
    assert functional_gap.criterion.probe_concentration == 1
    assert state_gap.reason == "overlaps_required_range"
    assert state_gap.objective.context == state.context
    assert state_gap.observation.bounds == pytest.approx((0.05, 0.2))
    matrix = plan_measurements(
        selection,
        proposals=(
            _proposal("function", 1, functional_gap),
            _proposal("state", 1, state_gap),
        ),
        budget=2,
        cost_unit="slots",
    )
    assert matrix.assess_outcomes({functional_gap: "meets"}) == {
        functional_gap.exposure: "unresolved"
    }
    assert matrix.assess_outcomes({functional_gap: "meets", state_gap: "meets"}) == {
        functional_gap.exposure: "meets"
    }


def test_dose_panel_retains_shared_controls_and_avoids_duplicate_target_branch():
    primary, comparison = (
        _functional_goal("target"),
        _functional_goal("comparison", maximum=1),
    )
    contrast = FunctionalSelectivityCriterion(
        "target", "comparison", 1, 1, 10, minimum=1
    )
    state = _state_goal("target")
    objective = AllostericDoseObjective(
        "target",
        (10,),
        "uM",
        {
            "target": FunctionalContext(primary, "shared"),
            "comparison": FunctionalContext(comparison, "shared"),
        },
        (contrast,),
        {10: state},
    )
    selection = select_allosteric_doses(
        {
            "ligand": {
                "target": _profile(
                    primary, "target", {(0, 0): 0, (1, 0): 1, (1, 10): 3}
                ),
                "comparison": _profile(
                    comparison,
                    "comparison",
                    {(0, 0): 0, (1, 0): 1, (0, 10): 0, (1, 10): 1},
                ),
            }
        },
        objective=objective,
    )
    function, comparison_gap, conformation = identify_measurement_gaps(selection)
    assert function.missing_conditions == (("target", ("intervention_only",)),)
    assert comparison_gap.missing_conditions == function.missing_conditions
    assert comparison_gap.criterion == contrast
    assert conformation.objective == state
    action = _proposal("matched control", 1, function, comparison_gap)
    plan = plan_measurements(
        selection, proposals=(action,), budget=1, cost_unit="slots"
    )
    assert len(plan.exposures[0].covered) == 2
    assert plan.exposures[0].remaining == (conformation,)


def test_rejects_unknown_requirements_and_incompatible_costs(study):
    gap, _, _ = identify_measurement_gaps(study)
    with pytest.raises(ValueError, match="current unresolved gaps"):
        plan_measurements(
            study,
            proposals=(_proposal("other", 1, replace(gap, reason="other")),),
            budget=1,
            cost_unit="slots",
        )
    with pytest.raises(ValueError, match="budget's cost unit"):
        plan_measurements(
            study,
            proposals=(_proposal("other unit", 1, gap, unit="hours"),),
            budget=1,
            cost_unit="slots",
        )
    with pytest.raises(ValueError, match="unique"):
        plan_measurements(
            study,
            proposals=(_proposal("id", 1, gap), _proposal("id", 0, gap)),
            budget=1,
            cost_unit="slots",
        )
    for value in (-1, float("nan"), True):
        with pytest.raises(ValueError, match="cost"):
            _proposal("invalid", value, gap)
    with pytest.raises(ValueError, match="budget"):
        plan_measurements(study, proposals=(), budget=-1, cost_unit="slots")
    empty = plan_measurements(study, proposals=(), budget=1, cost_unit="slots")
    with pytest.raises(ValueError, match="selected measurement gaps"):
        empty.assess_outcomes({gap: "meets"})
