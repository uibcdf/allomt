"""Interpret measured assembly distributions under allosteric interventions."""

from dataclasses import dataclass, replace
from math import fsum, isclose
from numbers import Integral
from typing import Literal

from .functional_modulation import (
    FunctionalChange,
    _difference,
    _direction,
    _neutral_margin,
    _text,
)
from .state_population import _Direction
from .thermodynamic_coupling import ThermodynamicQuantity

_Basis = Literal["particle_fraction", "subunit_fraction", "signal_fraction"]
_UNIT = "dimensionless"


def _exposure_history(labels):
    if isinstance(labels, str):
        raise TypeError("exposures must be an ordered sequence of labels")
    exposures = tuple(labels)
    for exposure in exposures:
        _text(exposure, "exposure")
    return exposures


@dataclass(frozen=True)
class AssemblyState:
    """A named assembly and the component counts of one particle."""

    assembly_id: str
    stoichiometry: tuple[tuple[str, int], ...]

    def __post_init__(self):
        _text(self.assembly_id, "assembly ID")
        components = {}
        for component, count in self.stoichiometry:
            _text(component, "assembly component")
            if component in components:
                raise ValueError("assembly component IDs must be distinct")
            if isinstance(count, bool) or not isinstance(count, Integral) or count <= 0:
                raise ValueError("assembly stoichiometries must be positive counts")
            components[component] = int(count)
        if not components:
            raise ValueError("an assembly needs at least one component")
        object.__setattr__(self, "stoichiometry", tuple(sorted(components.items())))


@dataclass(frozen=True)
class AssemblyDistributionContext:
    """Shared assembly identities, sample conditions, fraction basis and denominator."""

    target: str
    states: tuple[AssemblyState, ...]
    conditions: str
    basis: _Basis
    normalization: str

    def __post_init__(self):
        for name in ("target", "conditions", "normalization"):
            _text(getattr(self, name), name)
        states = tuple(self.states)
        if not states or any(not isinstance(state, AssemblyState) for state in states):
            raise ValueError("declare at least one AssemblyState")
        if len({state.assembly_id for state in states}) != len(states):
            raise ValueError("declared assembly IDs must be distinct")
        if self.basis not in (
            "particle_fraction",
            "subunit_fraction",
            "signal_fraction",
        ):
            raise ValueError("declare a particle, subunit or signal fraction basis")
        object.__setattr__(self, "states", states)


@dataclass(frozen=True)
class AssemblyFraction:
    """One supplied estimate in [0, 1] at the distribution's declared basis."""

    assembly_id: str
    estimate: ThermodynamicQuantity

    def __post_init__(self):
        _text(self.assembly_id, "assembly ID")
        if not isinstance(self.estimate, ThermodynamicQuantity):
            raise TypeError("assemble fractions as ThermodynamicQuantity records")
        lower, upper = self.estimate.bounds or (
            self.estimate.value,
            self.estimate.value,
        )
        if self.estimate.unit != _UNIT or lower < 0 or upper > 1:
            raise ValueError(
                "assembly estimates and bounds must be dimensionless fractions in [0, 1]"
            )


@dataclass(frozen=True)
class AssemblyDistribution:
    """Normalized observations with a source and ordered intervention history."""

    context: AssemblyDistributionContext
    exposures: tuple[str, ...]
    fractions: tuple[AssemblyFraction, ...]
    provenance: str

    def __post_init__(self):
        _text(self.provenance, "assembly distribution provenance")
        if not isinstance(self.context, AssemblyDistributionContext):
            raise TypeError("declare an AssemblyDistributionContext")
        exposures = _exposure_history(self.exposures)
        fractions = tuple(self.fractions)
        if any(not isinstance(row, AssemblyFraction) for row in fractions):
            raise TypeError("distribution estimates must be AssemblyFraction records")
        identifiers = {row.assembly_id for row in fractions}
        expected = {row.assembly_id for row in self.context.states}
        if len(identifiers) != len(fractions) or not identifiers <= expected:
            raise ValueError("each fraction must identify a distinct declared assembly")
        total = fsum(row.estimate.value for row in fractions)
        if total > 1 and not isclose(total, 1, rel_tol=0, abs_tol=1e-12):
            raise ValueError("the reported fractions cannot sum to more than one")
        object.__setattr__(self, "exposures", exposures)
        object.__setattr__(self, "fractions", fractions)

    @property
    def missing_assemblies(self) -> tuple[str, ...]:
        """Declared assemblies without an observation. A measured zero is observed."""
        observed = {row.assembly_id for row in self.fractions}
        return tuple(
            row.assembly_id
            for row in self.context.states
            if row.assembly_id not in observed
        )

    @property
    def unreported_fraction(self) -> float:
        """Point remainder of the declared denominator."""
        total = fsum(row.estimate.value for row in self.fractions)
        return 0.0 if isclose(total, 1, rel_tol=0, abs_tol=1e-12) else 1 - total


@dataclass(frozen=True)
class AssemblyShift:
    """A signed difference for one state in the declared fraction basis."""

    state: AssemblyState
    change: FunctionalChange | None
    direction: _Direction


@dataclass(frozen=True)
class AssemblyDistributionComparison:
    """The before/after distributions, per-state shifts and total variation."""

    reference: AssemblyDistribution
    treated: AssemblyDistribution
    neutral_margin: float
    shifts: tuple[AssemblyShift, ...]
    total_variation: ThermodynamicQuantity | None


@dataclass(frozen=True)
class AssemblyResponseComparison:
    """The change in the response to the same exposure after conditioning."""

    intervention: str
    response_margin: float
    without_background: AssemblyDistributionComparison
    with_background: AssemblyDistributionComparison
    response_differences: tuple[AssemblyShift, ...]


def _margin(neutral_margin):
    margin = _neutral_margin(neutral_margin)
    if margin > 1:
        raise ValueError("assembly fraction margins must lie in [0, 1]")
    return margin


def _shift(state, before, after, margin):
    difference = _difference(after, before)
    return AssemblyShift(state, difference, _direction(difference, margin))


def _same_context(reference, other):
    return set(reference.states) == set(other.states) and reference == replace(
        other, states=reference.states
    )


def _match_context(reference, other):
    if not _same_context(reference, other):
        raise ValueError(
            "assembly distributions require matching contexts, basis and normalization"
        )


def _total_variation(shifts):
    changes = tuple(row.change for row in shifts)
    if any(change is None for change in changes):
        return None
    value = min(1.0, fsum(abs(change.value) for change in changes) / 2)
    bounds = None
    if all(change.bounds is not None for change in changes):
        intervals = tuple(change.bounds for change in changes)
        lower = fsum(max(0.0, lo, -hi) for lo, hi in intervals) / 2
        upper = fsum(max(abs(lo), abs(hi)) for lo, hi in intervals) / 2
        bounds = (min(value, lower), min(1.0, max(value, upper)))
    return ThermodynamicQuantity(value, _UNIT, bounds)


def compare_assembly_distributions(
    reference: AssemblyDistribution,
    treated: AssemblyDistribution,
    *,
    neutral_margin: float = 0.0,
) -> AssemblyDistributionComparison:
    """Compare supplied fractions of the same assembly inventory.

    Fractions must share the reference preparation, basis and normalization.
    The shifts are treated minus reference in context order. Missing
    observations stay missing, and available intervals propagate by
    subtraction. The neutral margin is in fraction units.

    With complete observations, total variation is half the sum of absolute
    differences. When all intervals are available, the result bounds it with
    the sum of componentwise absolute-difference extrema, capped at one.
    This describes redistribution on the declared basis.
    """
    _match_context(reference.context, treated.context)
    margin = _margin(neutral_margin)
    before = {row.assembly_id: row.estimate for row in reference.fractions}
    after = {row.assembly_id: row.estimate for row in treated.fractions}
    shifts = tuple(
        _shift(
            state, before.get(state.assembly_id), after.get(state.assembly_id), margin
        )
        for state in reference.context.states
    )
    total_variation = (
        None
        if reference.unreported_fraction or treated.unreported_fraction
        else _total_variation(shifts)
    )
    return AssemblyDistributionComparison(
        reference, treated, margin, shifts, total_variation
    )


def compare_assembly_responses(
    reference: AssemblyDistribution,
    treated: AssemblyDistribution,
    background_reference: AssemblyDistribution,
    background_treated: AssemblyDistribution,
    *,
    response_margin: float = 0.0,
    neutral_margin: float = 0.0,
) -> AssemblyResponseComparison:
    """Compare the effect of one exposure with and without an ordered background.

    Each treated history must append the same single exposure to its
    corresponding reference history. The background reference must extend
    the initial reference history. Encode agent, level and any relevant
    timing in each exposure label. All four observations must share a context.

    The per-assembly contrast is the change with background minus the change
    without it. The four inputs each contribute once to the bounds. Use
    separate fraction margins for the individual shifts and the contrast.
    """
    if treated.exposures[:-1] != reference.exposures or not treated.exposures:
        raise ValueError("treated history must append one exposure to the reference")
    intervention = treated.exposures[-1]
    initial = reference.exposures
    background = background_reference.exposures
    if len(background) <= len(initial) or background[: len(initial)] != initial:
        raise ValueError("background reference must extend the initial history")
    if background_treated.exposures != (*background, intervention):
        raise ValueError("background treatment must append the same intervention")
    _match_context(reference.context, background_reference.context)
    margin = _margin(response_margin)
    without = compare_assembly_distributions(
        reference, treated, neutral_margin=neutral_margin
    )
    with_background = compare_assembly_distributions(
        background_reference, background_treated, neutral_margin=neutral_margin
    )
    conditioned = {row.state: row.change for row in with_background.shifts}
    differences = tuple(
        _shift(row.state, row.change, conditioned[row.state], margin)
        for row in without.shifts
    )
    return AssemblyResponseComparison(
        intervention, margin, without, with_background, differences
    )
