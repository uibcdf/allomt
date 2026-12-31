"""Bound assembly-weighted activity without replacing missing inputs by points."""

from dataclasses import dataclass
from fractions import Fraction

from ._private.validation import _sequence
from .assembly_distributions import AssemblyState, _exposure_history
from .assembly_function import AssemblyFunctionalContext
from .functional_modulation import _finite, _text


def _interval(values, name):
    values = _sequence(values, name)
    if len(values) != 2:
        raise ValueError(f"{name} requires lower and upper bounds")
    low, high = (_finite(value, name) for value in values)
    if low > high:
        raise ValueError(f"{name} must be ordered")
    return low, high


@dataclass(frozen=True)
class AssemblyActivityBounds:
    """Fraction and state-activity intervals on the declared normalization basis.

    Use (0, 1) for an entirely unknown fraction and None for unknown activity.
    Zero activity requires evidence, not merely the absence of a measurement.
    """

    state: AssemblyState
    fraction_bounds: tuple[float, float]
    activity_bounds: tuple[float, float] | None
    provenance: str

    def __post_init__(self):
        if not isinstance(self.state, AssemblyState):
            raise TypeError("supply an AssemblyState")
        _text(self.provenance, "bounds provenance")
        fractions = _interval(self.fraction_bounds, "fraction bounds")
        if fractions[0] < 0 or fractions[1] > 1:
            raise ValueError("fraction bounds must lie in [0, 1]")
        object.__setattr__(self, "fraction_bounds", fractions)
        if self.activity_bounds is not None:
            object.__setattr__(
                self,
                "activity_bounds",
                _interval(self.activity_bounds, "activity bounds"),
            )


@dataclass(frozen=True)
class BoundedAssemblyActivity:
    """Sharp box/simplex bounds and witnesses, conditional on supplied intervals."""

    context: AssemblyFunctionalContext
    exposures: tuple[str, ...]
    states: tuple[AssemblyActivityBounds, ...]
    assumptions: str
    status: str
    activity_bounds: tuple[float, float] | None
    lower_fractions: tuple[float, ...] | None
    upper_fractions: tuple[float, ...] | None
    missing_activities: tuple[str, ...]


def _extreme(states, low, high, maximize):
    activities = [
        Fraction(str(row.activity_bounds[int(maximize)]))
        if row.activity_bounds is not None
        else Fraction(0)
        for row in states
    ]
    weights = list(low)
    remaining = 1 - sum(weights)
    for i in sorted(range(len(states)), key=lambda i: activities[i], reverse=maximize):
        addition = min(remaining, high[i] - low[i])
        weights[i] += addition
        remaining -= addition
    value = sum(w * a for w, a in zip(weights, activities, strict=True))
    return _finite(float(value), "activity bound"), tuple(map(float, weights))


def bound_assembly_activity(context, *, exposures, states, assumptions):
    """Optimize sum(fraction * activity) with sum(fraction)=1 and given intervals.

    Nonnegative fractions allow each activity interval endpoint to be optimized
    independently; fill available fraction capacity in increasing/decreasing
    activity order. The resulting witnesses attain the bounds under the supplied
    box constraints. No midpoint estimates or per-state activities are invented.
    Unknown activity blocks a finite result if that state can carry positive mass.

    Declare an exhaustive state set, matched exposures and invariant linear
    per-state activities on the context's particle/subunit basis. These bounds
    are not statistical confidence intervals. Coupled input uncertainty can make
    them conservative; it must not be silently claimed to be independent data.
    """
    if not isinstance(context, AssemblyFunctionalContext):
        raise TypeError("supply an AssemblyFunctionalContext")
    _text(assumptions, "activity assumptions")
    exposures = _exposure_history(exposures)
    states = _sequence(states, "assembly bounds")
    if not states or any(not isinstance(row, AssemblyActivityBounds) for row in states):
        raise TypeError("supply nonempty AssemblyActivityBounds records")
    if len({row.state.assembly_id for row in states}) != len(states):
        raise ValueError("assembly IDs must be unique")
    low = tuple(Fraction(str(row.fraction_bounds[0])) for row in states)
    high = tuple(Fraction(str(row.fraction_bounds[1])) for row in states)
    if sum(low) > 1 or sum(high) < 1:
        raise ValueError("fraction intervals have no feasible normalized distribution")
    missing = tuple(
        row.state.assembly_id
        for i, row in enumerate(states)
        if row.activity_bounds is None and min(high[i], 1 - sum(low) + low[i]) > 0
    )
    if missing:
        return BoundedAssemblyActivity(
            context,
            exposures,
            states,
            assumptions,
            "missing_activity",
            None,
            None,
            None,
            missing,
        )
    lower, lower_weights = _extreme(states, low, high, False)
    upper, upper_weights = _extreme(states, low, high, True)
    return BoundedAssemblyActivity(
        context,
        exposures,
        states,
        assumptions,
        "bounded",
        (lower, upper),
        lower_weights,
        upper_weights,
        (),
    )
