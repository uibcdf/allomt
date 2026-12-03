from dataclasses import replace

import pytest

from allomt import (
    StateKineticContext,
    StateKineticEstimate,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    attach_state_kinetics,
    compare_state_kinetics,
    compare_state_populations,
)


@pytest.fixture
def states():
    active = StatePopulationContext(
        "receptor construct",
        "active",
        "active reporter assignment",
        "matched assay, exposure and time resolution",
        probe="probe",
        temperature=ThermodynamicQuantity(295, "K"),
    )
    inactive = replace(active, state="inactive", state_definition="inactive assignment")
    return active, inactive


def _rate(origin, destination):
    return StateKineticContext(
        origin, "transition_rate", "fit of the directed transition", destination
    )


def _dwell(state):
    return StateKineticContext(
        state, "mean_dwell_time", "mean time until leaving the state"
    )


def _estimate(context, modulator, value, unit, bounds=None, derivation=None):
    return StateKineticEstimate(
        context,
        modulator,
        ThermodynamicQuantity(value, unit, bounds),
        "declared estimate source",
        derivation,
    )


def _compare(context, *observations, modulator="modulator", **options):
    return compare_state_kinetics(
        context, modulator=modulator, observations=observations, **options
    )


def test_directed_rate_contrast_preserves_estimates_and_the_full_interval(states):
    context = _rate(*states)
    reference = _estimate(context, None, 2.5, "1/s", (2.25, 2.75))
    treated = _estimate(context, "modulator", 1, "1/s", (0.75, 1.25))
    shift = _compare(context, treated, reference)

    assert shift.context.origin.state == "active"
    assert shift.context.destination.state == "inactive"
    assert shift.reference is reference and shift.treated is treated
    assert shift.change == ThermodynamicQuantity(-1.5, "1/s", (-2, -1))
    assert shift.direction == "decreased"


def test_dwell_contrast_preserves_derivation_and_abstains_at_margin(states):
    context = _dwell(states[0])
    reference = _estimate(context, None, 0.25, "s", (0.125, 0.375), "from an exit rate")
    treated = _estimate(context, "modulator", 1, "s", (0.5, 1.5), "from an exit rate")
    shift = _compare(
        context, reference, treated, neutral_margin=ThermodynamicQuantity(0.125, "s")
    )

    assert shift.change == ThermodynamicQuantity(0.75, "s", (0.125, 1.375))
    assert shift.direction == "unresolved"
    assert shift.treated.derivation == "from an exit rate"


def test_point_only_and_missing_rate_estimates_remain_inspectable(states):
    context = _rate(*states)
    treated = _estimate(context, "modulator", 0, "1/s")
    reference = _estimate(context, None, 2, "1/s", (1, 3))

    point_only = _compare(context, reference, treated)
    missing = _compare(context, treated)

    assert point_only.change == ThermodynamicQuantity(-2, "1/s")
    assert point_only.direction == "unresolved"
    assert missing.change is None and missing.treated is treated
    assert missing.direction == "missing_conditions"


def test_rate_and_dwell_estimates_cannot_be_substituted_or_reversed(states):
    rate = _rate(*states)
    reversed_rate = _rate(*reversed(states))
    dwell = _dwell(states[0])
    for observation in (
        _estimate(reversed_rate, None, 1, "1/s"),
        _estimate(dwell, None, 1, "s"),
    ):
        with pytest.raises(ValueError, match="share the declared context"):
            _compare(rate, observation)
    with pytest.raises(ValueError, match="share the kinetic conditions"):
        _rate(states[0], replace(states[1], conditions="other time resolution"))
    with pytest.raises(ValueError, match="distinct"):
        _rate(states[0], states[0])


def test_kinetic_units_and_physically_valid_estimates(states):
    rate = _rate(*states)
    dwell = _dwell(states[0])
    with pytest.raises(ValueError, match="supplied in"):
        _estimate(rate, None, 1, "s")
    with pytest.raises(ValueError, match="nonnegative"):
        _estimate(rate, None, 1, "1/s", (-1, 2))
    with pytest.raises(ValueError, match="strictly positive"):
        _estimate(dwell, None, 0, "s")
    with pytest.raises(ValueError, match="fixed value"):
        _compare(rate, neutral_margin=ThermodynamicQuantity(0.1, "s"))


def _design(active):
    population = compare_state_populations(
        active,
        modulator="modulator",
        observations=(
            StatePopulation(
                active, None, ThermodynamicQuantity(0.25, "dimensionless"), "reference"
            ),
            StatePopulation(
                active,
                "modulator",
                ThermodynamicQuantity(0.5, "dimensionless"),
                "treated",
            ),
        ),
    )
    return assemble_conformational_design_evidence(population)


def _rates(context, modulator="modulator"):
    return _compare(
        context,
        _estimate(context, None, 2, "1/s"),
        _estimate(context, modulator, 1, "1/s"),
        modulator=modulator,
    )


def test_design_evidence_matches_the_state_at_either_transition_endpoint(states):
    active, inactive = states
    design = _design(active)
    entering = _rates(_rate(inactive, active))
    leaving = _rates(_rate(active, inactive))

    evidence = attach_state_kinetics(design, kinetics=(entering, leaving))

    assert evidence.design is design
    assert tuple(row.comparison for row in evidence.kinetics) == (entering, leaving)
    assert tuple(row.match.status for row in evidence.kinetics) == (
        "compatible",
        "compatible",
    )
    assert evidence.kinetics[0].comparison.context.destination is active


def test_design_evidence_records_state_intervention_and_missing_context(states):
    active, inactive = states
    different = _rate(
        replace(active, state_definition="different assignment"), inactive
    )
    unknown_temperature = _rate(
        replace(active, temperature=None), replace(inactive, temperature=None)
    )
    evidence = attach_state_kinetics(
        _design(active),
        kinetics=(
            _rates(different, modulator="different ligand"),
            _compare(unknown_temperature),
            _compare(_dwell(inactive)),
        ),
    )
    different, incomplete, different_state = (row.match for row in evidence.kinetics)
    assert different.status == "incompatible"
    assert different.mismatches == ("state_definition", "modulator")
    assert incomplete.status == "incomplete"
    assert incomplete.missing == ("temperature", "kinetic_contrast")
    assert different_state.status == "incompatible"
    assert "state" in different_state.mismatches
