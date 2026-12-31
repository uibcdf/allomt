"""Predict two-ligand linkage from three matched conditional populations."""

from dataclasses import dataclass
from fractions import Fraction
from math import fsum, isclose

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import ENSEMBLE
from .ensemble_linkage import _positive_ratio, _validate_binding_context
from .functional_modulation import _finite, _text
from .thermodynamic_coupling import BindingCycleContext


@dataclass(frozen=True)
class BindingPopulationState:
    """One shared state in ligand-free and exactly singly occupied ensembles.

    Values are dimensionless probabilities. A missing state or zero reference
    support cannot be repaired by a pseudocount. Zero singly occupied mass is
    permitted as an explicit model boundary, not an inferred sampling absence.
    """

    state: str
    definition: str
    unbound: float
    modulator_only: float
    probe_only: float
    provenance: str

    def __post_init__(self):
        for field in ("state", "definition", "provenance"):
            _text(getattr(self, field), field)
        for field in ("unbound", "modulator_only", "probe_only"):
            value = _finite(getattr(self, field), field)
            if not 0 <= value <= 1:
                raise ValueError("state probabilities must lie in [0, 1]")
            if field == "unbound" and value == 0:
                raise ValueError("every declared state needs positive unbound support")
            object.__setattr__(self, field, value)


@dataclass(frozen=True)
class PopulationLinkage(CitedResult):
    """A point forecast conditional on matched populations and within-state independence."""

    context: BindingCycleContext
    modulator: str
    probe: str
    states: tuple[BindingPopulationState, ...]
    assumptions: str
    association_ratio: float
    both: tuple[tuple[str, float], ...] | None
    status: str


def _population_ratio(columns):
    distributions = []
    for values in columns:
        if not isclose(fsum(values), 1, rel_tol=0, abs_tol=1e-12):
            raise ValueError("each population distribution must sum to one")
        exact = tuple(map(Fraction, values))
        distributions.append(tuple(value / sum(exact) for value in exact))
    terms = tuple(m * r / p for p, m, r in zip(*distributions, strict=True))
    total = sum(terms)
    ratio = _positive_ratio(total, 1) if total else 0.0
    both = (
        tuple(
            _positive_ratio(value, total, name="joint population") if value else 0.0
            for value in terms
        )
        if total
        else None
    )
    return ratio, both


def predict_population_linkage(context, *, modulator, probe, states, assumptions):
    """Compute alpha = sum(q_modulator * q_probe / p_unbound).

    This is an algebraic population form of the existing ensemble linkage model:
    q_modulator is p*m/E[m], q_probe is p*r/E[r]. Two distinct noncompeting ligands
    must bind independently within each exhaustive shared state at equilibrium.
    The caller records how those assumptions and occupancy conditions are met.
    Mixed finite-concentration distributions and populations fitted using the
    withheld double-occupancy endpoint are not eligible independent predictions.

    Normalize only summation roundoff within 1e-12. Exact intermediate fractions
    avoid arbitrary affinity scales and underflow in q*q/p. No uncertainty or
    equilibrium inference is performed. Disjoint occupied support returns zero
    linkage and no double-occupancy distribution.
    """
    _validate_binding_context(context, modulator, probe)
    _text(assumptions, "population and independence assumptions")
    states = _sequence(states, "binding populations")
    if not states or any(not isinstance(row, BindingPopulationState) for row in states):
        raise TypeError("supply nonempty BindingPopulationState records")
    if len({row.state for row in states}) != len(states):
        raise ValueError("state identities must be unique")
    ratio, joint = _population_ratio(
        tuple(
            tuple(getattr(row, field) for row in states)
            for field in ("unbound", "modulator_only", "probe_only")
        )
    )
    both = (
        None
        if joint is None
        else tuple((row.state, p) for row, p in zip(states, joint, strict=True))
    )
    return PopulationLinkage(
        context,
        modulator,
        probe,
        states,
        assumptions,
        ratio,
        both,
        "predicted" if joint is not None else "no_joint_support",
        attribution=record(
            "predict_population_linkage",
            (ENSEMBLE, "population form of within-state-independent ensemble linkage"),
        ),
    )
