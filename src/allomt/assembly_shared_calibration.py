"""Intersect observed constraints on a two-state activity difference."""

from dataclasses import dataclass
from fractions import Fraction

from ._private.validation import _sequence
from .assembly_model_check import AssemblyModelCheck
from .functional_modulation import _finite


@dataclass(frozen=True)
class TwoStateActivityConstraint:
    exposures: tuple[str, ...]
    fraction_change: float | None
    difference_bounds: tuple[float, float] | None
    status: str


@dataclass(frozen=True)
class SharedAssemblyCalibrationCheck:
    contrasts: tuple[AssemblyModelCheck, ...]
    state_order: tuple[str, str]
    constraints: tuple[TwoStateActivityConstraint, ...]
    feasible_difference: tuple[float, float] | None
    status: str


def _exact(value):
    return Fraction(str(value))


def _float_interval(bounds):
    return tuple(_finite(float(x), "state activity difference") for x in bounds)


def _fixed_second_fraction(assembly):
    for state in assembly.states:
        if state.fraction_bounds[0] != state.fraction_bounds[1]:
            return None
    return _exact(assembly.states[1].fraction_bounds[0])


def check_shared_two_state_calibration(contrasts):
    """Check simultaneous compatibility of multiple two-state activity contrasts.

    Require a shared model reference and a single exactly bounded observed
    reference. Each matched contrast uses exact fractions. The observed change
    constrains (activity of state 2 minus activity of state 1) through its signed
    fraction change. Intersect those intervals with the common calibration.
    This fits observed contrasts. Absolute activity and uncertain shared
    reference values require additional constraints.
    """
    contrasts = _sequence(contrasts, "checked assembly contrasts")
    if len(contrasts) < 2 or any(
        not isinstance(c, AssemblyModelCheck) for c in contrasts
    ):
        raise ValueError("supply at least two AssemblyModelCheck records")
    anchor = contrasts[0].prediction.reference
    if len(anchor.states) != 2 or any(
        c.prediction.reference != anchor for c in contrasts
    ):
        raise ValueError("contrasts need the same two-state model reference")
    if len({c.prediction.intervention.exposures for c in contrasts}) != len(contrasts):
        raise ValueError("treated exposure histories must be distinct")
    state_order = tuple(state.state.assembly_id for state in anchor.states)
    reference = contrasts[0].observed.reference
    exact_anchor = (
        reference is not None
        and reference.bounds == (reference.value, reference.value)
        and all(c.observed.reference == reference for c in contrasts)
    )
    prior = tuple(state.activity_bounds for state in anchor.states)
    baseline = _fixed_second_fraction(anchor)
    bounded = (
        baseline is not None
        and exact_anchor
        and all(bound is not None for bound in prior)
    )
    low, high = (
        (
            _exact(prior[1][0]) - _exact(prior[0][1]),
            _exact(prior[1][1]) - _exact(prior[0][0]),
        )
        if bounded
        else (None, None)
    )
    records = []
    unresolved, contradiction = not bounded, False
    for contrast in contrasts:
        treated = contrast.prediction.intervention
        fraction = _fixed_second_fraction(treated)
        change = contrast.change
        delta = (
            fraction - baseline
            if fraction is not None and baseline is not None
            else None
        )
        bounds = None
        if not bounded or delta is None or change is None or change.bounds is None:
            status = "unresolved"
            unresolved = True
        else:
            minimum = (
                _exact(contrast.observed.treated.bounds[0])
                - _exact(reference.value)
                - _exact(contrast.tolerance)
            )
            maximum = (
                _exact(contrast.observed.treated.bounds[1])
                - _exact(reference.value)
                + _exact(contrast.tolerance)
            )
            if delta:
                constraint = tuple(sorted((minimum / delta, maximum / delta)))
                bounds = _float_interval(constraint)
                low, high = max(low, constraint[0]), min(high, constraint[1])
                status = "constrained"
            elif minimum <= 0 <= maximum:
                status = "unchanged_fraction_compatible"
            else:
                status = "unchanged_fraction_contradiction"
                contradiction = True
        records.append(
            TwoStateActivityConstraint(
                treated.exposures,
                None if delta is None else float(delta),
                bounds,
                status,
            )
        )
    if contradiction or (low is not None and low > high):
        status = "incompatible"
    elif unresolved:
        status = "unresolved"
    else:
        status = "compatible"
    return SharedAssemblyCalibrationCheck(
        contrasts,
        state_order,
        tuple(records),
        _float_interval((low, high)) if status == "compatible" else None,
        status,
    )
