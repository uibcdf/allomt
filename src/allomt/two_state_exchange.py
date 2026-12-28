"""Separate occupancy and relaxation changes for a two-state intervention."""

from copy import deepcopy
from dataclasses import dataclass, replace
from fractions import Fraction
from math import exp, expm1
from typing import Literal

from ._ackredit import CitedResult, record
from ._references import RATE_SOURCES, RELAXATION, data_sources
from .functional_modulation import _difference, _direction, _finite, _neutral_margin
from .state_kinetics import StateKineticEstimate, StateKineticShift
from .state_population import (
    StatePopulation,
    StatePopulationShift,
    _Direction,
    compare_state_populations,
)
from .thermodynamic_coupling import ThermodynamicQuantity, _fixed_quantity

_Pattern = Literal[
    "population_only",
    "relaxation_only",
    "both",
    "within_margins",
    "unresolved",
    "missing_rates",
]


@dataclass(frozen=True)
class TwoStateExchange:
    """One condition under the reversible two-state model.

    The stationary fraction refers to the forward destination. The sum of
    directed rates has units 1/s and its reciprocal is in seconds.
    """

    stationary: StatePopulation
    exchange_rate: ThermodynamicQuantity
    relaxation_time: ThermodynamicQuantity


@dataclass(frozen=True)
class TwoStateExchangeComparison(CitedResult):
    """Joint comparison with original directed estimates and their provenance."""

    forward: StateKineticShift
    reverse: StateKineticShift
    reference: TwoStateExchange | None
    treated: TwoStateExchange | None
    population: StatePopulationShift
    relaxation_time_change: ThermodynamicQuantity | None
    relaxation_time_margin: ThermodynamicQuantity
    relaxation_time_direction: _Direction

    @property
    def pattern(self) -> _Pattern:
        """Classify only when both intervals resolve their respective margins."""
        if self.reference is None or self.treated is None:
            return "missing_rates"
        p, t = self.population.direction, self.relaxation_time_direction
        if "unresolved" in (p, t):
            return "unresolved"
        if p == "within_margin":
            return "within_margins" if t == "within_margin" else "relaxation_only"
        return "population_only" if t == "within_margin" else "both"

    def compare_at_time(
        self, *, initial_population: float, delay: ThermodynamicQuantity
    ) -> StatePopulationShift:
        """Predict the B fraction contrast after a common preparation.

        Supply a fixed initial B fraction and a nonnegative fixed delay in
        seconds. The model uses constant rates in each arm from time zero.
        The returned context includes the preparation and delay to distinguish
        this prediction from a stationary population measurement.
        """
        start = _finite(initial_population, "initial population")
        if not 0 <= start <= 1:
            raise ValueError("initial population must lie in [0, 1]")
        seconds = _fixed_quantity(delay, "s", "delay")
        if seconds < 0:
            raise ValueError("delay must be nonnegative")
        state = self.population.context
        context = replace(
            state,
            conditions=f"{state.conditions} | two-state model, initial fraction "
            f"of {state.state} = {start}, delay = {seconds} s",
        )
        observations = []
        for a, b in (
            (self.forward.reference, self.reverse.reference),
            (self.forward.treated, self.reverse.treated),
        ):
            if a is None or b is None:
                continue
            estimate = _fraction(a.estimate, b.estimate, start=start, seconds=seconds)
            observations.append(
                StatePopulation(context, a.modulator, estimate, _source(a, b))
            )
        prediction = compare_state_populations(
            context,
            modulator=self.forward.modulator,
            observations=observations,
            neutral_margin=self.population.neutral_margin,
        )
        return replace(
            prediction,
            attribution=_credit(
                "TwoStateExchangeComparison.compare_at_time", self.forward, self.reverse
            ),
        )


def _credit(operation, forward, reverse):
    rates = (forward.reference, forward.treated, reverse.reference, reverse.treated)
    return record(
        operation,
        (RELAXATION, "first-order relaxation of a reversible two-state system"),
        sources=data_sources(rates, RATE_SOURCES),
    )


def _source(forward, reverse):
    def describe(observation):
        context = observation.context
        label = f"{context.origin.state} to {context.destination.state}"
        derivation = f" ({observation.derivation})" if observation.derivation else ""
        return f"{label} from {observation.provenance}{derivation}"

    return f"Two-state prediction using {describe(forward)} and {describe(reverse)}"


def _fraction(forward, reverse, *, start=None, seconds=None):
    def evaluate(a, b):
        # Round the ratio once. Rounding a + b first can reverse the
        # ordering of stationary fractions for nearly identical rates.
        entry = Fraction(a)
        equilibrium = float(entry / (entry + Fraction(b)))
        if not 0 < equilibrium < 1:
            raise ValueError("stationary fraction outside usable floating-point range")
        if start is None:
            return equilibrium
        elapsed = (a + b) * seconds
        # Avoid losing a small initial response or the late exponential tail.
        if elapsed < 0.5:
            return start + (equilibrium - start) * -expm1(-elapsed)
        return equilibrium + (start - equilibrium) * exp(-elapsed)

    value = evaluate(forward.value, reverse.value)
    bounds = None
    if forward.bounds is not None and reverse.bounds is not None:
        # Increasing the entry rate or decreasing the exit rate increases B
        # at every positive time. Include the point because rounding in
        # the transient can invert nearly coincident endpoints.
        estimates = (
            value,
            evaluate(forward.bounds[0], reverse.bounds[1]),
            evaluate(forward.bounds[1], reverse.bounds[0]),
        )
        bounds = (min(estimates), max(estimates))
    return ThermodynamicQuantity(value, "dimensionless", bounds)


def _condition(forward, reverse):
    if forward is None or reverse is None:
        return None
    a, b = forward.estimate, reverse.estimate
    rate_bounds = time_bounds = None
    if a.bounds is not None and b.bounds is not None:
        rate_bounds = (a.bounds[0] + b.bounds[0], a.bounds[1] + b.bounds[1])
        time_bounds = (1 / rate_bounds[1], 1 / rate_bounds[0])
    rate = ThermodynamicQuantity(a.value + b.value, "1/s", rate_bounds)
    time = ThermodynamicQuantity(1 / rate.value, "s", time_bounds)
    stationary = StatePopulation(
        forward.context.destination,
        forward.modulator,
        _fraction(a, b),
        _source(forward, reverse),
    )
    return TwoStateExchange(stationary, rate, time)


def _check_rates(shift):
    if not isinstance(shift, StateKineticShift):
        raise TypeError("supply two StateKineticShift results")
    if shift.context.endpoint != "transition_rate":
        raise ValueError("two-state exchange requires directed transition rates")
    for observation, expected in (
        (shift.reference, None),
        (shift.treated, shift.modulator),
    ):
        if observation is None:
            continue
        if not isinstance(observation, StateKineticEstimate):
            raise TypeError("each rate requires a StateKineticEstimate")
        if observation.context != shift.context or observation.modulator != expected:
            raise ValueError("rate evidence must match its transition and condition")
        rate = observation.estimate
        if rate.value <= 0 or (rate.bounds is not None and rate.bounds[0] <= 0):
            raise ValueError(
                "reversible exchange requires strictly positive rates and bounds"
            )


def compare_two_state_exchange(
    forward: StateKineticShift,
    reverse: StateKineticShift,
    *,
    population_margin: float = 0.0,
    relaxation_time_margin: ThermodynamicQuantity | None = None,
) -> TwoStateExchangeComparison:
    """Distinguish population redistribution from a change in relaxation time.

    Supply A to B and B to A results of `compare_state_kinetics` for the
    same modulator. Assume a closed, time-homogeneous two-state process with
    positive first-order rates in 1/s. The stationary B fraction is the
    forward rate divided by the sum. Relaxation time is the reciprocal of
    that sum, distinct from the mean dwell time in either state.

    Report treated minus reference. Compare the whole enclosing interval
    with each nonnegative margin, in fractions and seconds respectively.
    Supplied bounds must hold jointly. A missing rate leaves that condition
    unavailable. A point estimate without bounds leaves direction unresolved.
    """
    _check_rates(forward)
    _check_rates(reverse)
    if forward.modulator != reverse.modulator:
        raise ValueError("both transitions must use the same modulator")
    if (
        forward.context.origin != reverse.context.destination
        or forward.context.destination != reverse.context.origin
    ):
        raise ValueError(
            "forward and reverse transitions must exchange the same states"
        )
    if relaxation_time_margin is None:
        relaxation_time_margin = ThermodynamicQuantity(0, "s")
    margin = _neutral_margin(
        _fixed_quantity(relaxation_time_margin, "s", "relaxation time margin")
    )
    reference = _condition(forward.reference, reverse.reference)
    treated = _condition(forward.treated, reverse.treated)
    population = compare_state_populations(
        forward.context.destination,
        modulator=forward.modulator,
        observations=[
            arm.stationary for arm in (reference, treated) if arm is not None
        ],
        neutral_margin=population_margin,
    )
    change = _difference(
        treated.relaxation_time if treated else None,
        reference.relaxation_time if reference else None,
    )
    time_change = (
        ThermodynamicQuantity(change.value, change.unit, change.bounds)
        if change
        else None
    )
    direction = _direction(change, margin)
    credit = _credit("compare_two_state_exchange", forward, reverse)
    return TwoStateExchangeComparison(
        forward,
        reverse,
        reference,
        treated,
        replace(population, attribution=deepcopy(credit)),
        time_change,
        relaxation_time_margin,
        direction,
        attribution=credit,
    )
