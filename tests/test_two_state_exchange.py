"""Exchange comparisons use matched directed rates and a fixed initial preparation."""

from dataclasses import replace
from itertools import product
from math import exp, inf, log, nextafter
from pathlib import Path
from runpy import run_path

import pytest

from allomt import (
    StateKineticContext,
    StateKineticEstimate,
    StatePopulationContext,
    ThermodynamicQuantity,
    compare_state_kinetics,
    compare_two_state_exchange,
)

A = StatePopulationContext("receptor", "A", "x < 0", "buffer", probe="probe")
B = replace(A, state="B", state_definition="x >= 0")


def _rate(value, bounds=True):
    if bounds is True:
        bounds = (value, value)
    return ThermodynamicQuantity(value, "1/s", bounds)


def _time(value):
    return ThermodynamicQuantity(value, "s")


def _directed(origin, destination, before, after, modulator="M"):
    context = StateKineticContext(origin, "transition_rate", "joint fit", destination)
    observations = [
        StateKineticEstimate(
            context, ligand, rate, f"{origin.state} to {destination.state}"
        )
        for ligand, rate in ((None, before), (modulator, after))
        if rate is not None
    ]
    return compare_state_kinetics(
        context, modulator=modulator, observations=observations
    )


def _compare(a, b, c, d, **options):
    return compare_two_state_exchange(
        _directed(A, B, a, c), _directed(B, A, b, d), **options
    )


@pytest.fixture
def example(monkeypatch):
    path = Path(__file__).resolve().parents[1] / "examples"
    monkeypatch.syspath_prepend(str(path))
    return run_path(str(path / "compare_two_state_exchange.py"))


def test_control_patterns_and_exact_transients(example):
    results = example["run"]()
    assert set(results) == {"M", "P", "F", "K", "N", "mixed", "incomplete"}
    for key in ("M", "F", "N"):
        assert results[key].pattern == "within_margins"
    for key, pattern, dp, dt, delayed in [
        ("P", "population_only", 0.5, 0, 1 / 4),
        ("K", "relaxation_only", 0, -3 / 16, 7 / 64),
        ("mixed", "both", 0.5, -1 / 8, 7 / 16),
    ]:
        result = results[key]
        assert result.pattern == pattern
        assert result.reference.exchange_rate == _rate(4)
        assert result.reference.relaxation_time == ThermodynamicQuantity(
            0.25, "s", (0.25, 0.25)
        )
        assert result.population.change.value == dp
        assert result.relaxation_time_change.value == dt
        transient = result.compare_at_time(initial_population=0, delay=example["DELAY"])
        assert transient.change.value == pytest.approx(delayed)
        assert transient.context != result.population.context
        assert transient.context.state == result.population.context.state
        assert transient.modulator == result.population.modulator
        assert "delay" in transient.context.conditions


def test_same_equilibrium_has_transients_of_both_signs_or_none():
    result = _compare(*map(_rate, (1, 3, 4, 12)))
    assert result.relaxation_time_direction == "decreased"
    assert result.population.direction == "within_margin"
    for start, expected in (
        (0, "increased"),
        (0.25, "within_margin"),
        (1, "decreased"),
    ):
        transient = result.compare_at_time(
            initial_population=start, delay=_time(log(2) / 4)
        )
        assert transient.direction == expected
        assert (
            result.compare_at_time(
                initial_population=start, delay=_time(0)
            ).change.value
            == 0
        )
        assert (
            result.compare_at_time(
                initial_population=start, delay=_time(1e6)
            ).change.value
            == 0
        )


def test_independent_poisson_jump_expansion():
    # Uniformization. Advance the embedded discrete chain at Poisson event times.
    for a, b in product((0.25, 1, 3), repeat=2):
        result = _compare(*map(_rate, (1, 3, a, b)))
        frequency = max(a, b)
        for start, t in product((0, 0.3, 1), (0.01, 0.2, 2)):
            probability = start
            weight = exp(-frequency * t)
            expected = 0
            for n in range(80):
                expected += weight * probability
                probability = (1 - probability) * a / frequency + probability * (
                    1 - b / frequency
                )
                weight *= frequency * t / (n + 1)
            transient = result.compare_at_time(initial_population=start, delay=_time(t))
            assert transient.treated.estimate.value == pytest.approx(
                expected, abs=2e-15
            )


def test_swapping_endpoints_and_changing_time_scale():
    forward = _directed(A, B, _rate(1), _rate(3))
    reverse = _directed(B, A, _rate(3), _rate(2))
    result = compare_two_state_exchange(forward, reverse)
    swapped = compare_two_state_exchange(reverse, forward)
    faster = _compare(*map(_rate, (8, 24, 24, 16)))
    assert swapped.population.context == A
    assert result.population.context == B
    assert swapped.population.change.value == pytest.approx(
        -result.population.change.value
    )
    assert swapped.relaxation_time_change == result.relaxation_time_change
    assert faster.population.change == result.population.change
    assert (
        faster.relaxation_time_change.value == result.relaxation_time_change.value / 8
    )
    transient = result.compare_at_time(initial_population=0.3, delay=_time(0.15))
    complement = swapped.compare_at_time(initial_population=0.7, delay=_time(0.15))
    scaled = faster.compare_at_time(initial_population=0.3, delay=_time(0.15 / 8))
    assert transient.change == scaled.change
    assert transient.change.value == pytest.approx(-complement.change.value)


def test_joint_bounds_cover_all_rate_corners_for_equilibrium_time_and_transient():
    bounds = [(0.8, 1.2), (2.6, 3.4), (3.5, 4.5), (11, 13)]
    result = _compare(*(_rate(sum(pair) / 2, pair) for pair in bounds))
    assert result.reference.exchange_rate.bounds == pytest.approx((3.4, 4.6))
    assert result.reference.relaxation_time.bounds == pytest.approx((1 / 4.6, 1 / 3.4))
    assert result.population.direction == "unresolved"
    assert result.relaxation_time_direction == "decreased"
    assert result.pattern == "unresolved"
    for initial in (0, 0.4, 1):

        def changes(comparison):
            transient = comparison.compare_at_time(
                initial_population=initial, delay=_time(0.07)
            )
            return (
                comparison.population.change,
                comparison.relaxation_time_change,
                transient.change,
            )

        corners = [
            changes(_compare(*map(_rate, values))) for values in product(*bounds)
        ]
        for index, quantity in enumerate(changes(result)):
            values = [row[index].value for row in corners]
            assert quantity.bounds == pytest.approx((min(values), max(values)))


def test_margins_are_inclusive_and_specific_to_each_endpoint():
    rates = list(map(_rate, (1, 3, 6, 2)))
    assert _compare(*rates, population_margin=0.5).pattern == "relaxation_only"
    assert (
        _compare(*rates, relaxation_time_margin=_time(0.125)).pattern
        == "population_only"
    )
    assert (
        _compare(
            *rates, population_margin=0.5, relaxation_time_margin=_time(0.125)
        ).pattern
        == "within_margins"
    )


def test_preserve_incomplete_conditions_and_missing_bounds():
    unknown = _compare(_rate(1), _rate(3), _rate(4, None), _rate(12))
    assert unknown.pattern == unknown.relaxation_time_direction == "unresolved"
    assert unknown.treated.exchange_rate.bounds is None
    assert unknown.population.change.bounds is None
    assert unknown.relaxation_time_change == _time(-3 / 16)
    assert (
        unknown.compare_at_time(initial_population=0, delay=_time(1)).direction
        == "unresolved"
    )
    for i in range(4):
        values = list(map(_rate, (1, 3, 4, 12)))
        values[i] = None
        missing = _compare(*values)
        assert missing.pattern == "missing_rates"
        assert (missing.reference is None) == (i < 2)
        assert (missing.treated is None) == (i >= 2)
        assert missing.relaxation_time_change is None
        assert missing.population.change is None
        assert (
            missing.compare_at_time(initial_population=0, delay=_time(1)).change is None
        )
        assert missing.relaxation_time_direction == "missing_conditions"
    assert _compare(None, None, None, None).pattern == "missing_rates"


def test_aurora_rates_retain_derivation_and_distinguish_dwell_from_relaxation(example):
    result, observed = example["aurora_a"]()
    assert result.pattern == "both"
    assert result.reverse.reference.derivation and result.reverse.treated.derivation
    assert "10.1039" in result.forward.reference.provenance
    transient = result.compare_at_time(initial_population=0, delay=_time(0.1))
    for shift in (result.population, transient):
        assert result.reverse.reference.derivation in shift.reference.provenance
        assert result.reverse.treated.derivation in shift.treated.provenance
        assert result.forward.treated.provenance in shift.treated.provenance
    assert result.population.change.value == pytest.approx(0.3)
    assert result.population.change.bounds == pytest.approx((0.2, 0.39855072463768115))
    assert observed["change"]["value"] == 0.31
    assert result.treated.relaxation_time.value == pytest.approx(1 / 3)
    assert result.relaxation_time_change.value == pytest.approx(1 / 9)
    assert result.relaxation_time_direction == "increased"
    assert (
        result.treated.relaxation_time.value
        != 1 / result.reverse.treated.estimate.value
    )


def test_only_reciprocal_transition_rates_with_matching_states_are_comparable():
    forward = _directed(A, B, _rate(1), _rate(2))
    reverse = _directed(B, A, _rate(3), _rate(2))
    dwell = compare_state_kinetics(
        StateKineticContext(B, "mean_dwell_time", "residence in B"),
        modulator="M",
        observations=[],
    )
    with pytest.raises(TypeError, match="StateKineticShift"):
        compare_two_state_exchange(forward, reverse.reference)
    with pytest.raises(ValueError, match="transition rates"):
        compare_two_state_exchange(forward, dwell)
    with pytest.raises(ValueError, match="same modulator"):
        compare_two_state_exchange(forward, _directed(B, A, None, None, "other"))
    for invalid in (
        forward,
        _directed(replace(B, state_definition="x >= 1"), A, _rate(1), _rate(2)),
        _directed(replace(B, probe=None), replace(A, probe=None), None, None),
    ):
        with pytest.raises(ValueError, match="same states"):
            compare_two_state_exchange(forward, invalid)
    for invalid in (
        replace(reverse, treated=forward.treated),
        replace(reverse, reference=reverse.treated),
    ):
        with pytest.raises(ValueError, match="transition and condition"):
            compare_two_state_exchange(forward, invalid)
    with pytest.raises(TypeError, match="StateKineticEstimate"):
        compare_two_state_exchange(forward, replace(reverse, treated=_rate(2)))


@pytest.mark.parametrize("rate", [_rate(0), _rate(1, (0, 2))])
def test_irreversible_limits_are_outside_the_model_even_for_partial_inputs(rate):
    with pytest.raises(ValueError, match="strictly positive"):
        _compare(None, None, None, rate)


def test_population_margins_and_initial_fractions_are_dimensionless():
    rates = list(map(_rate, (1, 3, 4, 12)))
    result = _compare(*rates)
    for invalid in (-0.01, 1.01, True, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            _compare(*rates, population_margin=invalid)
        with pytest.raises(ValueError):
            result.compare_at_time(initial_population=invalid, delay=_time(1))


def test_time_arguments_require_fixed_nonnegative_seconds():
    rates = list(map(_rate, (1, 3, 4, 12)))
    result = _compare(*rates)
    for invalid, error in (
        (1, TypeError),
        (_time(-0.01), ValueError),
        (_rate(1, None), ValueError),
        (ThermodynamicQuantity(1, "s", (1, 1)), ValueError),
    ):
        with pytest.raises(error):
            _compare(*rates, relaxation_time_margin=invalid)
        with pytest.raises(error):
            result.compare_at_time(initial_population=0, delay=invalid)


def test_short_time_response_and_long_time_limit():
    result = _compare(*map(_rate, (1, 3, 4, 12)))
    short = result.compare_at_time(initial_population=0, delay=_time(1e-18))
    assert short.change.value == pytest.approx(3e-18, rel=1e-14, abs=0)
    long = result.compare_at_time(initial_population=0, delay=_time(1e308))
    assert long.change == result.population.change


def test_roundoff_preserves_nearly_coincident_bounds():
    def narrow(value):
        return _rate(value, (nextafter(value, 0), nextafter(value, inf)))

    result = _compare(narrow(0.3), _rate(0.1), narrow(0.1), _rate(0.2))
    assert result.reference.stationary.estimate == ThermodynamicQuantity(
        0.75, "dimensionless", (0.75, 0.75)
    )
    transient = result.compare_at_time(initial_population=0.5, delay=_time(1))
    estimate = transient.treated.estimate
    assert estimate.bounds[0] <= estimate.value <= estimate.bounds[1]
    assert estimate.value == pytest.approx(1 / 3 + exp(-0.3) / 6)


@pytest.mark.parametrize("a,b", [(1e308, 1e308), (1e-320, 1e-320), (1, 1e-200)])
def test_unrepresentable_rates_times_or_stationary_fractions_are_rejected(a, b):
    with pytest.raises(ValueError, match="finite|floating-point"):
        _compare(_rate(a), _rate(b), None, None)
