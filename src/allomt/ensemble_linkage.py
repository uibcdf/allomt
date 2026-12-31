"""Predict equilibrium linkage through redistribution of a discrete ensemble."""

from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction
from math import fsum

from ._ackredit import CitedResult, record
from ._references import ENSEMBLE
from .functional_modulation import _finite, _text
from .thermodynamic_coupling import BindingCycleContext


@dataclass(frozen=True)
class EnsembleBindingState:
    """One mutually exclusive state and its binding preferences.

    Supply a ligand-free probability and two positive, dimensionless relative
    association constants. Each ligand uses its own common scale across all
    states. State definitions must be shared across occupancy conditions.
    """

    state: str
    definition: str
    population: float
    modulator_factor: float
    probe_factor: float
    provenance: str

    def __post_init__(self):
        for field in ("state", "definition", "provenance"):
            _text(getattr(self, field), field)
        for field in ("population", "modulator_factor", "probe_factor"):
            value = _finite(getattr(self, field), field)
            if value <= 0:
                raise ValueError(f"{field} must be strictly positive")
            object.__setattr__(self, field, value)
        if self.population > 1:
            raise ValueError("population must be at most one")


@dataclass(frozen=True)
class ConditionalStateFractions:
    """Reference input and unitless state probabilities at fixed occupancies."""

    reference: EnsembleBindingState
    modulator_only: float
    probe_only: float
    both: float


@dataclass(frozen=True)
class EnsembleLinkage(CitedResult):
    """State distributions and the unitless occupied/vacant association ratio."""

    context: BindingCycleContext
    modulator: str
    probe: str
    states: tuple[ConditionalStateFractions, ...]
    association_ratio: float


def _weights(state):
    # Exact products of binary floats avoid overflow or underflow from
    # arbitrary association scales in these small discrete ensembles.
    p = Fraction(state.population)
    m = Fraction(state.modulator_factor)
    r = Fraction(state.probe_factor)
    return p, p * m, p * r, p * m * r


def _positive_ratio(numerator, denominator, *, name="association ratio"):
    try:
        value = float(numerator / denominator)
    except OverflowError as exc:
        raise ValueError(f"{name} exceeds floating-point range") from exc
    if value == 0:
        raise ValueError("positive model result underflows floating-point range")
    return value


def _validate_binding_context(context, modulator, probe):
    if not isinstance(context, BindingCycleContext):
        raise TypeError("ensemble linkage requires a BindingCycleContext")
    _text(modulator, "modulator")
    _text(probe, "probe")
    if modulator == probe:
        raise ValueError("probe and modulator must be distinct")


def predict_ensemble_linkage(
    context: BindingCycleContext,
    *,
    modulator: str,
    probe: str,
    states: Iterable[EnsembleBindingState],
) -> EnsembleLinkage:
    """Forecast binding linkage due solely to equilibrium redistribution.

    Declare two distinct ligands at noncompeting sites and a complete set
    of states in the same binding context. Binding events must be independent
    conditional on state. The three predicted populations are proportional
    to p*m, p*r and p*m*r for ligand-free state probability p and modulator and
    probe association factors m and r. The reciprocal linkage ratio is
    E[m*r] / (E[m] E[r]). Values above one favor probe association when
    the modulator is bound. All numerical results are dimensionless points.

    Reject missing support, duplicate state names, sums farther than 1e-12
    from one and unrepresentable results. Normalize roundoff within that
    tolerance. Input order and provenance are retained. No treated
    measurements, concentrations or transition rates enter this forecast.
    """
    _validate_binding_context(context, modulator, probe)

    records = tuple(states)
    if not records:
        raise ValueError("supply at least one populated state")
    if not all(isinstance(row, EnsembleBindingState) for row in records):
        raise TypeError("states must be EnsembleBindingState instances")
    if len({row.state for row in records}) != len(records):
        raise ValueError("state names must be unique")
    if abs(fsum(row.population for row in records) - 1) > 1e-12:
        raise ValueError("ligand-free populations must sum to one")

    weights = tuple(_weights(row) for row in records)
    z_empty, z_mod, z_probe, z_joint = map(sum, zip(*weights, strict=True))
    fractions = tuple(
        ConditionalStateFractions(
            row,
            _positive_ratio(m, z_mod),
            _positive_ratio(r, z_probe),
            _positive_ratio(mr, z_joint),
        )
        for row, (_, m, r, mr) in zip(records, weights, strict=True)
    )
    return EnsembleLinkage(
        context,
        modulator,
        probe,
        fractions,
        _positive_ratio(z_joint * z_empty, z_mod * z_probe),
        attribution=record(
            "predict_ensemble_linkage",
            (ENSEMBLE, "ligand-dependent reweighting of ensemble states"),
        ),
    )
