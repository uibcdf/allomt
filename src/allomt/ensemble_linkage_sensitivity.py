"""Propagate a joint population segment through equilibrium linkage."""

from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction
from math import fsum
from struct import unpack
from typing import Literal

from ._ackredit import CitedResult, record
from ._references import ENSEMBLE
from .ensemble_linkage import _positive_ratio, _validate_binding_context
from .functional_modulation import _finite, _text
from .thermodynamic_coupling import BindingCycleContext

# Positive finite IEEE 754 doubles have the same order as their unsigned bits.
_LARGEST_FINITE = 0x7FEFFFFFFFFFFFFF


@dataclass(frozen=True)
class EnsemblePopulationState:
    """One state on both endpoint axes with fixed relative association factors."""

    state: str
    definition: str
    start_population: float
    end_population: float
    modulator_factor: float
    probe_factor: float
    provenance: str

    def __post_init__(self):
        for name in ("state", "definition", "provenance"):
            _text(getattr(self, name), name)
        for name in ("start_population", "end_population"):
            value = _finite(getattr(self, name), name)
            if not 0 <= value <= 1:
                raise ValueError(f"{name} must be between zero and one")
            object.__setattr__(self, name, value)
        for name in ("modulator_factor", "probe_factor"):
            value = _finite(getattr(self, name), name)
            if value <= 0:
                raise ValueError(f"{name} must be strictly positive")
            object.__setattr__(self, name, value)


@dataclass(frozen=True)
class EnsembleLinkageSensitivity(CitedResult):
    """Dimensionless endpoint ratios, outward bounds and direction over a segment."""

    context: BindingCycleContext
    modulator: str
    probe: str
    population_provenance: str
    states: tuple[EnsemblePopulationState, ...]
    endpoint_ratios: tuple[float, float]
    association_bounds: tuple[float, float]
    direction: Literal["enhanced", "weakened", "neutral", "unresolved"]


def _moments(populations, factors):
    total = sum(populations)
    return tuple(
        sum(p * f for p, f in zip(populations, term, strict=True)) / total
        for term in zip(*factors, strict=True)
    )


def _double(bits):
    return unpack(">d", bits.to_bytes(8, "big"))[0]


def _quadratic_range(constant, linear, quadratic):
    values = [constant, constant + linear + quadratic]
    if quadratic and 0 < -linear / (2 * quadratic) < 1:
        values.append(constant - linear**2 / (4 * quadratic))
    return min(values), max(values)


def _enclosing_bound(gap, *, upper):
    # Locate the first representable value at or above the extremum.
    lower, higher = 1, _LARGEST_FINITE
    while lower < higher:
        middle = (lower + higher) // 2
        if gap(Fraction(_double(middle)))[upper] > 0:
            lower = middle + 1
        else:
            higher = middle
    value = _double(lower)
    if not upper and gap(Fraction(value))[0] < 0:
        return _double(lower - 1)
    return value


def assess_ensemble_linkage_sensitivity(
    context: BindingCycleContext,
    *,
    modulator: str,
    probe: str,
    states: Iterable[EnsemblePopulationState],
    population_provenance: str,
) -> EnsembleLinkageSensitivity:
    """Bound equilibrium linkage on the mixtures of two population vectors.

    The population vectors share a state axis and binding factors. Both
    must sum to one within 1e-12. Roundoff is normalized before interpolating,
    and a state may have zero mass. Binding is independent within each state.
    Bounds enclose the entire segment, including any interior extrema.
    Endpoint ratios follow the supplied start and end order.

    The direction is enhanced or weakened only when the exact range is
    entirely above or below one. An identically neutral ratio gives neutral.
    Any other range touching or crossing one is unresolved.

    The supplied vectors determine which mixtures are covered. Population
    inference and uncertainty in the association factors are outside this
    calculation. An interval beyond the positive finite float range raises
    ValueError.
    """
    _validate_binding_context(context, modulator, probe)
    _text(population_provenance, "population_provenance")
    rows = tuple(states)
    if not rows:
        raise ValueError("supply at least one ensemble state")
    if not all(isinstance(row, EnsemblePopulationState) for row in rows):
        raise TypeError("states must be EnsemblePopulationState instances")
    if len({row.state for row in rows}) != len(rows):
        raise ValueError("state names must be unique")

    factors = []
    for row in rows:
        mod, prb = Fraction(row.modulator_factor), Fraction(row.probe_factor)
        factors.append((mod, prb, mod * prb))

    moments = []
    for name in ("start_population", "end_population"):
        populations = tuple(Fraction(getattr(row, name)) for row in rows)
        if abs(fsum(populations) - 1) > 1e-12:
            raise ValueError(f"{name} fractions must sum to one")
        moments.append(_moments(populations, factors))
    (mod_start, probe_start, joint_start), (mod_end, probe_end, joint_end) = moments
    mod_slope, probe_slope = mod_end - mod_start, probe_end - probe_start
    den_start = mod_start * probe_start
    den_linear = mod_start * probe_slope + probe_start * mod_slope
    den_quadratic = mod_slope * probe_slope
    joint_slope = joint_end - joint_start

    def gap(threshold):
        # Both marginal means stay positive on this segment. Subtract
        # threshold times their product before checking the sign.
        return _quadratic_range(
            joint_start - threshold * den_start,
            joint_slope - threshold * den_linear,
            -threshold * den_quadratic,
        )

    if gap(Fraction(_double(1)))[0] < 0:
        raise ValueError("association ratio bounds underflow positive float range")
    if gap(Fraction(_double(_LARGEST_FINITE)))[1] > 0:
        raise ValueError("association ratio bounds exceed finite float range")

    minimum, maximum = gap(1)
    if minimum > 0:
        direction = "enhanced"
    elif maximum < 0:
        direction = "weakened"
    elif minimum == maximum == 0:
        direction = "neutral"
    else:
        direction = "unresolved"

    return EnsembleLinkageSensitivity(
        context,
        modulator,
        probe,
        population_provenance,
        rows,
        (
            _positive_ratio(joint_start, den_start),
            _positive_ratio(joint_end, mod_end * probe_end),
        ),
        (_enclosing_bound(gap, upper=False), _enclosing_bound(gap, upper=True)),
        direction,
        attribution=record(
            "assess_ensemble_linkage_sensitivity",
            (ENSEMBLE, "ligand-dependent reweighting of ensemble states"),
        ),
    )
