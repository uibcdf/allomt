"""Resolve changes in an allosteric reporter across matched conformational states."""

from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction
from math import fsum

from ._ackredit import CitedResult, record
from ._references import SHAPLEY
from .functional_modulation import _finite, _text
from .state_population import StatePopulation


@dataclass(frozen=True)
class StateReporterMoments:
    """Conditional mean and population variance of one dimensionless reporter.

    Identify its selection, definition and common scale in `reporter`. The
    population record carries the state definition, treatment and conditions.
    Both moments refer to the same state and sampling measure as its fraction.
    """

    population: StatePopulation
    reporter: str
    mean: float
    variance: float
    provenance: str

    def __post_init__(self):
        if not isinstance(self.population, StatePopulation):
            raise TypeError("reporter moments require a StatePopulation")
        fraction = self.population.estimate
        if fraction.value == 0:
            raise ValueError("each state needs positive population in both conditions")
        if fraction.bounds not in (None, (fraction.value, fraction.value)):
            raise ValueError("supply point populations for each joint realization")
        _text(self.reporter, "reporter")
        _text(self.provenance, "reporter provenance")
        object.__setattr__(self, "mean", _finite(self.mean, "reporter mean"))
        object.__setattr__(
            self, "variance", _finite(self.variance, "reporter variance")
        )
        if self.variance < 0:
            raise ValueError("reporter variance must be nonnegative")


@dataclass(frozen=True)
class ReporterMoments:
    """Unitless moments across states, including both terms of total variance."""

    mean: float
    variance: float
    within_state_variance: float
    between_state_variance: float


@dataclass(frozen=True)
class ReporterFluctuationChange(CitedResult):
    """Treated minus reference moments and three signed variance contributions."""

    modulator: str
    reporter: str
    observations: tuple[StateReporterMoments, ...]
    reference: ReporterMoments
    treated: ReporterMoments
    reweighted_reference: ReporterMoments
    mean_change: float
    variance_change: float
    population_contribution: float
    within_state_contribution: float
    state_mean_contribution: float


def _match(records, modulator):
    if not records:
        raise ValueError("supply a nonempty set of reporter observations")
    if not all(isinstance(row, StateReporterMoments) for row in records):
        raise TypeError("observations must be StateReporterMoments instances")
    first = records[0]
    common = first.population.context
    if common.probe == modulator:
        raise ValueError("fixed probe and modulator must be distinct")
    reference, treated = {}, {}
    for row in records:
        population = row.population
        context = population.context
        if row.reporter != first.reporter:
            raise ValueError("all states must use the same reporter")
        if any(
            getattr(context, key) != getattr(common, key)
            for key in ("target", "conditions", "probe", "temperature")
        ):
            raise ValueError("all populations must share the same experimental context")
        if population.modulator not in (None, modulator):
            raise ValueError("use the reference or the named modulator")
        arm = reference if population.modulator is None else treated
        if context.state in arm:
            raise ValueError("duplicate state in one condition")
        arm[context.state] = row
    if reference.keys() != treated.keys():
        raise ValueError("supply the same state set in both conditions")
    for state in reference:
        if reference[state].population.context != treated[state].population.context:
            raise ValueError("state definitions must match between conditions")
    return reference, treated


def _weights(rows):
    values = {name: row.population.estimate.value for name, row in rows.items()}
    if abs(fsum(values.values()) - 1) > 1e-12:
        raise ValueError("state populations in each condition must sum to one")
    weights = {name: Fraction(value) for name, value in values.items()}
    total = sum(weights.values())
    return {name: weight / total for name, weight in weights.items()}


def _rounded(value):
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError("reporter result exceeds floating-point range") from exc
    if value and result == 0:
        raise ValueError("reporter result underflows floating-point range")
    return result


@dataclass(frozen=True)
class _Mixture:
    mean: Fraction
    within: Fraction
    between: Fraction

    @property
    def variance(self):
        return self.within + self.between

    def summary(self):
        return ReporterMoments(
            _rounded(self.mean),
            _rounded(self.variance),
            _rounded(self.within),
            _rounded(self.between),
        )


def _mixture(weights, rows):
    # Keep small shifts when reporter centers have a large common offset.
    centers = {name: Fraction(row.mean) for name, row in rows.items()}
    mean = sum(w * centers[name] for name, w in weights.items())
    within = sum(w * Fraction(rows[name].variance) for name, w in weights.items())
    between = sum(w * (centers[name] - mean) ** 2 for name, w in weights.items())
    return _Mixture(mean, within, between)


def decompose_reporter_fluctuations(
    *, modulator: str, observations: Iterable[StateReporterMoments]
) -> ReporterFluctuationChange:
    """Compare a dimensionless reporter before and after adding a modulator.

    Supply one observation per mutually exclusive state in each condition,
    using a null modulator for the reference. Both distributions must be
    complete and sum to one within 1e-12. Roundoff is normalized separately.
    Repeat the calculation on joint draws to study sampling uncertainty.

    Average the two orders of replacing populations and state moments.
    Population changes affect both terms of total variance. Conditional
    variance changes affect its within-state term, and movements of state
    means affect its between-state term. The three contributions add to the
    variance change before rounding. The reweighted reference instead keeps
    reference moments fixed at treated populations. This descriptive split
    depends on the state definitions and cannot establish causation or entropy.
    """
    _text(modulator, "modulator")
    records = tuple(observations)
    reference, treated = _match(records, modulator)
    p, q = _weights(reference), _weights(treated)
    before, after = _mixture(p, reference), _mixture(q, treated)
    forward, reverse = _mixture(q, reference), _mixture(p, treated)
    population = (
        forward.variance - before.variance + after.variance - reverse.variance
    ) / 2
    within = (reverse.within - before.within + after.within - forward.within) / 2
    centers = (reverse.between - before.between + after.between - forward.between) / 2
    return ReporterFluctuationChange(
        modulator=modulator,
        reporter=records[0].reporter,
        observations=records,
        reference=before.summary(),
        treated=after.summary(),
        reweighted_reference=forward.summary(),
        mean_change=_rounded(after.mean - before.mean),
        variance_change=_rounded(after.variance - before.variance),
        population_contribution=_rounded(population),
        within_state_contribution=_rounded(within),
        state_mean_contribution=_rounded(centers),
        attribution=record(
            "decompose_reporter_fluctuations",
            (SHAPLEY, "average marginal contributions over replacement orders"),
        ),
    )
