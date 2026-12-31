"""Assembly activity differences with calibration shared across exposures."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product

from .assembly_bounds import BoundedAssemblyActivity
from .functional_modulation import _finite, _text


@dataclass(frozen=True)
class AssemblyContrastWitness:
    reference_fractions: tuple[float, ...]
    intervention_fractions: tuple[float, ...]
    activities: tuple[float | None, ...]


@dataclass(frozen=True)
class BoundedAssemblyContrast:
    reference: BoundedAssemblyActivity
    intervention: BoundedAssemblyActivity
    assumptions: str
    status: str
    change_bounds: tuple[float, float] | None
    lower_witness: AssemblyContrastWitness | None
    upper_witness: AssemblyContrastWitness | None
    missing_activities: tuple[str, ...]
    activity_vertices: int
    max_activity_vertices: int


def _simplex(rows):
    low = tuple(Fraction(str(r.fraction_bounds[0])) for r in rows)
    high = tuple(Fraction(str(r.fraction_bounds[1])) for r in rows)
    if sum(low) > 1 or sum(high) < 1:
        raise ValueError("fraction bounds have no normalized feasible distribution")
    return (
        tuple(max(low[i], 1 - sum(high) + high[i]) for i in range(len(rows))),
        tuple(min(high[i], 1 - sum(low) + low[i]) for i in range(len(rows))),
    )


def _fixed_activity_extreme(activities, low, high, maximize):
    fractions = list(low)
    remaining = 1 - sum(fractions)
    for i in sorted(
        range(len(activities)), key=lambda i: activities[i], reverse=maximize
    ):
        addition = min(remaining, high[i] - low[i])
        fractions[i] += addition
        remaining -= addition
    value = sum(a * f for a, f in zip(activities, fractions, strict=True))
    return value, tuple(map(float, fractions))


def bound_assembly_activity_contrast(
    reference,
    intervention,
    *,
    assumptions,
    max_activity_vertices=4096,
):
    """Sharp bounds for sum((f_intervention-f_reference)*shared_activity).

    Use identical state definitions and activity intervals in the two supplied
    bounds results. Fraction box/simplex constraints are separate by condition;
    each state's calibration is the same unknown value in both conditions.
    For fixed activity, each fraction optimum is linear. Global extrema occur
    at activity-box vertices; enumerate only nondegenerate calibrated intervals
    within the explicit budget. Return over_budget instead of an approximate
    claim. Unknown activities cancel only when both feasible fractions are
    fixed and equal. Bounds are conditional ranges, not confidence intervals.
    """
    if any(
        not isinstance(r, BoundedAssemblyActivity) for r in (reference, intervention)
    ):
        raise TypeError("supply two BoundedAssemblyActivity records")
    _text(assumptions, "shared calibration and fraction assumptions")
    if type(max_activity_vertices) is not int or max_activity_vertices < 1:
        raise ValueError("max_activity_vertices must be a positive integer")
    if reference.context != intervention.context:
        raise ValueError(
            "assembly contrasts require the same context and normalization"
        )
    if tuple(r.state for r in reference.states) != tuple(
        r.state for r in intervention.states
    ):
        raise ValueError("ordered assembly state identities must match")
    if tuple(r.activity_bounds for r in reference.states) != tuple(
        r.activity_bounds for r in intervention.states
    ):
        raise ValueError(
            "both conditions must use the same shared activity calibration"
        )
    p_low, p_high = _simplex(reference.states)
    q_low, q_high = _simplex(intervention.states)
    missing = tuple(
        r.state.assembly_id
        for i, r in enumerate(reference.states)
        if r.activity_bounds is None
        and not (p_low[i] == p_high[i] == q_low[i] == q_high[i])
    )
    options = tuple(
        (Fraction(0),)
        if r.activity_bounds is None
        else tuple(dict.fromkeys(Fraction(str(v)) for v in r.activity_bounds))
        for r in reference.states
    )
    vertices = 1
    for values in options:
        vertices *= len(values)
    status = (
        "missing_activity"
        if missing
        else "over_budget"
        if vertices > max_activity_vertices
        else "bounded"
    )
    low, high, lower, upper = None, None, None, None
    if status == "bounded":
        for activities in product(*options):
            pmin, pmin_w = _fixed_activity_extreme(activities, p_low, p_high, False)
            pmax, pmax_w = _fixed_activity_extreme(activities, p_low, p_high, True)
            qmin, qmin_w = _fixed_activity_extreme(activities, q_low, q_high, False)
            qmax, qmax_w = _fixed_activity_extreme(activities, q_low, q_high, True)
            calibration = tuple(
                None if r.activity_bounds is None else float(a)
                for r, a in zip(reference.states, activities, strict=True)
            )
            if low is None or qmin - pmax < low:
                low, lower = (
                    qmin - pmax,
                    AssemblyContrastWitness(pmax_w, qmin_w, calibration),
                )
            if high is None or qmax - pmin > high:
                high, upper = (
                    qmax - pmin,
                    AssemblyContrastWitness(pmin_w, qmax_w, calibration),
                )
    bounds = (
        None
        if low is None
        else (
            _finite(float(low), "lower contrast"),
            _finite(float(high), "upper contrast"),
        )
    )
    return BoundedAssemblyContrast(
        reference,
        intervention,
        assumptions,
        status,
        bounds,
        lower,
        upper,
        missing,
        vertices,
        max_activity_vertices,
    )
