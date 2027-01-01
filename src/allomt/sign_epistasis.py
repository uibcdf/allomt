"""Classify observed mutation-effect reversals without conflating response scales."""

from dataclasses import dataclass

from ._ackredit import CitedResult, record
from ._references import SIGN_EPISTASIS
from .functional_modulation import FunctionalChange, _difference, _neutral_margin
from .functional_mutation import MutationEpistasis


@dataclass(frozen=True)
class MutationBackgroundEffect:
    mutation: str
    background: str
    effect: FunctionalChange | None
    point_direction: str
    bounded_direction: str


@dataclass(frozen=True)
class MutationSignEpistasis(CitedResult):
    cycle: MutationEpistasis
    neutral_margin: float
    effects: tuple[MutationBackgroundEffect, ...]
    point_reversals: tuple[bool | None, bool | None]
    bounded_reversals: tuple[bool | None, bool | None]
    point_class: str
    bounded_class: str


def _sign(value, margin):
    return (
        "positive" if value > margin else "negative" if value < -margin else "neutral"
    )


def _effect(mutation, background, after, before, margin):
    change = _difference(after, before)
    point = "missing" if change is None else _sign(change.value, margin)
    bounded = "unresolved"
    if change is None:
        bounded = "missing"
    elif change.bounds is not None:
        low, high = change.bounds
        bounded = (
            "positive"
            if low > margin
            else "negative"
            if high < -margin
            else "neutral"
            if -margin <= low and high <= margin
            else "unresolved"
        )
    return MutationBackgroundEffect(mutation, background, change, point, bounded)


def _reversal(first, second):
    if first not in ("positive", "negative") or second not in ("positive", "negative"):
        return None
    return first != second


def _classify(reversals):
    if None in reversals:
        return (
            "sign_present_reciprocity_unresolved" if True in reversals else "unresolved"
        )
    return (
        "reciprocal_sign"
        if all(reversals)
        else "single_sign"
        if any(reversals)
        else "no_sign_reversal"
    )


def classify_mutation_sign_epistasis(cycle, *, neutral_margin):
    """Assess each mutation on WT and on the other mutation's background.

    Sign epistasis means a mutation's measured effect reverses sign; reciprocal
    sign epistasis requires both reversals. Point and enclosing-bound decisions
    are separate. Effects in the neutral band cannot resolve a strict reversal.
    Supplied readout bounds are not assumed to be simultaneous confidence bounds.
    This classification is invariant under strictly increasing response transforms
    only when the neutral margin is zero. Fitness interpretations require actual
    fitness; a binding/abundance response is not automatically evolutionary fitness
    or evidence of allosteric modulation. Reuse the cycle's exact response field.
    """
    if not isinstance(cycle, MutationEpistasis):
        raise TypeError("supply a MutationEpistasis result")
    margin = _neutral_margin(neutral_margin)
    reference = cycle.first_effect.reference
    first, second, double = (
        c.variant
        for c in (cycle.first_effect, cycle.second_effect, cycle.double_effect)
    )
    if (
        cycle.second_effect.reference != reference
        or cycle.double_effect.reference != reference
    ):
        raise ValueError("cycle comparisons must share the same reference observation")
    values = tuple(
        getattr(v.modulation, cycle.response)
        for v in (reference, first, second, double)
    )
    r, a, b, d = values
    effects = (
        _effect("first", "reference", a, r, margin),
        _effect("first", "second", d, b, margin),
        _effect("second", "reference", b, r, margin),
        _effect("second", "first", d, a, margin),
    )
    point = tuple(
        _reversal(effects[i].point_direction, effects[i + 1].point_direction)
        for i in (0, 2)
    )
    bounded = tuple(
        _reversal(effects[i].bounded_direction, effects[i + 1].bounded_direction)
        for i in (0, 2)
    )
    criteria = (
        (
            (
                SIGN_EPISTASIS,
                "single and reciprocal sign reversals on the declared mutation-cycle response",
            ),
        )
        if all(v is not None for v in values)
        else ()
    )
    return MutationSignEpistasis(
        cycle,
        margin,
        effects,
        point,
        bounded,
        _classify(point),
        _classify(bounded),
        attribution=record("classify_mutation_sign_epistasis", *criteria),
    )
