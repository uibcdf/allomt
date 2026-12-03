from dataclasses import replace

import pytest

from allomt import (
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    StateKineticContext,
    StateKineticEstimate,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    attach_state_kinetics,
    compare_state_kinetics,
    compare_state_populations,
    select_conformational_candidates,
)


@pytest.fixture
def active():
    return StatePopulationContext(
        "declared receptor",
        "active",
        "active state assigned with the reference reporter",
        "matched assay and fixed probe exposure",
        probe="probe",
    )


def _population(context, candidate, treated=0.50, bounds=(0.375, 0.625)):
    reference = StatePopulation(
        context,
        None,
        ThermodynamicQuantity(0.25, "dimensionless", (0.25, 0.25)),
        "reference source",
    )
    observations = [reference]
    if treated is not None:
        observations.append(
            StatePopulation(
                context,
                candidate,
                ThermodynamicQuantity(treated, "dimensionless", bounds),
                "candidate measurement at its declared exposure",
            )
        )
    shift = compare_state_populations(
        context, modulator=candidate, observations=observations
    )
    return assemble_conformational_design_evidence(shift)


def _dwell(active):
    return StateKineticContext(
        active, "mean_dwell_time", "mean duration per active visit"
    )


def _shift(context, candidate, unit="s", treated=2.0, bounds=(1.50, 2.50)):
    return compare_state_kinetics(
        context,
        modulator=candidate,
        observations=(
            StateKineticEstimate(
                context, None, ThermodynamicQuantity(1, unit, (1, 1)), "reference"
            ),
            StateKineticEstimate(
                context,
                candidate,
                ThermodynamicQuantity(treated, unit, bounds),
                "candidate",
            ),
        ),
    )


def _objective(active, kinetic_context=None, unit="s"):
    population = ConformationalDesignCriterion("dimensionless", minimum=0.125)
    criteria = (population,)
    if kinetic_context is not None:
        criteria += (
            ConformationalDesignCriterion(
                unit, minimum=0.5, kinetic_context=kinetic_context
            ),
        )
    return ConformationalDesignObjective(active, criteria)


def test_conformational_selection_requires_every_declared_interval(active):
    dwell = _dwell(active)
    met = attach_state_kinetics(
        _population(active, "meets"), kinetics=(_shift(dwell, "meets"),)
    )
    overlapping = attach_state_kinetics(
        _population(active, "overlap", treated=0.375, bounds=(0.25, 0.5)),
        kinetics=(_shift(dwell, "overlap"),),
    )
    candidates = {
        "meets": met,
        "overlap": overlapping,
        "fails": _population(active, "fails", treated=0.125, bounds=(0.125, 0.125)),
        "only population": _population(active, "only population"),
    }
    selection = select_conformational_candidates(
        _objective(active, dwell), candidates=candidates
    )

    assert selection.selected == ("meets",)
    assert tuple(row.candidate_id for row in selection.decisions) == tuple(candidates)
    assert [row.status for row in selection.decisions] == [
        "meets",
        "unresolved",
        "fails",
        "unresolved",
    ]
    assert selection.decisions[0].evidence is met
    assert selection.decisions[0].criteria[0].change.bounds[0] == 0.125
    assert selection.decisions[0].criteria[1].change.bounds[0] == 0.5
    assert selection.decisions[1].criteria[0].reason == "overlaps_required_range"
    assert selection.decisions[2].criteria[0].reason == "outside_required_range"
    assert selection.decisions[2].criteria[1].reason == "missing_kinetic_comparison"


def test_kinetic_criteria_use_the_exact_directed_transition(active):
    inactive = replace(active, state="inactive", state_definition="inactive assignment")
    entering = StateKineticContext(inactive, "transition_rate", "rate", active)
    leaving = StateKineticContext(active, "transition_rate", "rate", inactive)
    evidence = attach_state_kinetics(
        _population(active, "ligand"), kinetics=(_shift(leaving, "ligand", "1/s"),)
    )

    result = select_conformational_candidates(
        _objective(active, entering, unit="1/s"), candidates={"ligand": evidence}
    )

    assert result.decisions[0].status == "unresolved"
    assert result.decisions[0].criteria[1].reason == "missing_kinetic_comparison"
    assert evidence.kinetics[0].match.status == "compatible"


def test_duplicate_or_incompatible_kinetic_reports_leave_the_criterion_unresolved(
    active,
):
    dwell = _dwell(active)
    left = _shift(dwell, "duplicate")
    duplicate = attach_state_kinetics(
        _population(active, "duplicate"), kinetics=(left, left)
    )
    incompatible = attach_state_kinetics(
        _population(active, "candidate"), kinetics=(_shift(dwell, "another exposure"),)
    )
    incomplete = attach_state_kinetics(
        _population(active, "partial"),
        kinetics=(compare_state_kinetics(dwell, modulator="partial", observations=()),),
    )

    result = select_conformational_candidates(
        _objective(active, dwell),
        candidates={
            "duplicate": duplicate,
            "candidate": incompatible,
            "partial": incomplete,
        },
    )

    assert result.selected == ()
    assert tuple(row.criteria[1].reason for row in result.decisions) == (
        "ambiguous_kinetic_comparison",
        "incompatible_kinetic_evidence",
        "incomplete_kinetic_evidence",
    )


@pytest.mark.parametrize(
    ("treated", "expected"),
    [(None, "missing_population_contrast"), (0.8, "missing_bounds")],
)
def test_population_measurement_availability_is_visible(active, treated, expected):
    evidence = _population(active, "ligand", treated, bounds=None)
    result = select_conformational_candidates(
        _objective(active), candidates={"ligand": evidence}
    )
    assert result.decisions[0].status == "unresolved"
    assert result.decisions[0].criteria[0].reason == expected


def test_mismatched_population_context_abstains_for_that_candidate(active):
    mismatched = _population(
        replace(active, conditions="different probe dose"), "other"
    )
    result = select_conformational_candidates(
        _objective(active),
        candidates={"other": mismatched, "meets": _population(active, "meets")},
    )
    assert result.selected == ("meets",)
    assert result.decisions[0].criteria[0].reason == "incompatible_population_context"
    assert result.decisions[0].evidence is mismatched


def test_upper_threshold_supports_a_goal_of_reducing_the_population(active):
    objective = ConformationalDesignObjective(
        active, (ConformationalDesignCriterion("dimensionless", maximum=-0.125),)
    )
    candidates = {
        "reduces": _population(
            active, "reduces", treated=0.125, bounds=(0.0625, 0.125)
        ),
        "increases": _population(active, "increases"),
    }
    selection = select_conformational_candidates(objective, candidates=candidates)

    assert selection.selected == ("reduces",)
    assert selection.decisions[0].criteria[0].change.bounds[1] == -0.125
    assert selection.decisions[1].status == "fails"


def test_kinetic_only_objective_can_use_kinetics_without_a_population_change(active):
    dwell = _dwell(active)
    objective = ConformationalDesignObjective(
        active,
        (ConformationalDesignCriterion("s", minimum=0.5, kinetic_context=dwell),),
    )
    evidence = attach_state_kinetics(
        _population(active, "ligand", treated=None), kinetics=(_shift(dwell, "ligand"),)
    )
    assert select_conformational_candidates(
        objective, candidates={"ligand": evidence}
    ).selected == ("ligand",)


def test_objectives_check_threshold_units_ranges_and_canonical_identities(active):
    with pytest.raises(ValueError, match="must use dimensionless"):
        ConformationalDesignCriterion("percent", minimum=10)
    with pytest.raises(ValueError, match="must use s"):
        ConformationalDesignCriterion(
            "1/s", minimum=0.1, kinetic_context=_dwell(active)
        )
    with pytest.raises(ValueError, match="at most"):
        ConformationalDesignCriterion("dimensionless", minimum=0.25, maximum=0.125)
    with pytest.raises(ValueError, match="lie in"):
        ConformationalDesignCriterion("dimensionless", minimum=10)
    criterion = ConformationalDesignCriterion("dimensionless", minimum=0.1)
    with pytest.raises(ValueError, match="one criterion per"):
        ConformationalDesignObjective(active, (criterion, criterion))
    with pytest.raises(ValueError, match="defined design state"):
        _objective(active, _dwell(replace(active, state="other")))
    with pytest.raises(ValueError, match="population intervention"):
        select_conformational_candidates(
            _objective(active), candidates={"alias": _population(active, "ligand")}
        )
