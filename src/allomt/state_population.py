"""Compare supplied conformational populations across an allosteric intervention."""

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Literal

from ._ackredit import CitedResult, record
from ._references import RATE_SOURCES, data_sources
from .functional_modulation import _difference, _direction, _neutral_margin, _text
from .thermodynamic_coupling import ThermodynamicQuantity, _fixed_quantity

_POPULATION_UNIT = "dimensionless"
_Direction = Literal[
    "increased", "decreased", "within_margin", "unresolved", "missing_conditions"
]


@dataclass(frozen=True)
class StatePopulationContext:
    """Identify the target, state and comparator conditions of one estimate."""

    target: str
    state: str
    state_definition: str
    conditions: str
    probe: str | None = None
    temperature: ThermodynamicQuantity | None = None

    def __post_init__(self):
        for name in ("target", "state", "state_definition", "conditions"):
            _text(getattr(self, name), name)
        if self.probe is not None:
            _text(self.probe, "fixed probe")
        if self.temperature is not None:
            if _fixed_quantity(self.temperature, "K", "temperature") <= 0:
                raise ValueError("temperature must be strictly positive")


@dataclass(frozen=True)
class StatePopulation:
    """A supplied state fraction at a declared condition with its provenance."""

    context: StatePopulationContext
    modulator: str | None
    estimate: ThermodynamicQuantity
    provenance: str

    def __post_init__(self):
        if not isinstance(self.context, StatePopulationContext):
            raise TypeError("state population requires a StatePopulationContext")
        if self.modulator is not None:
            _text(self.modulator, "modulator")
        _text(self.provenance, "population estimate provenance")
        if not isinstance(self.estimate, ThermodynamicQuantity):
            raise TypeError("population estimate requires a ThermodynamicQuantity")
        if self.estimate.unit != _POPULATION_UNIT:
            raise ValueError("supply the population as a dimensionless fraction")
        value = self.estimate.value
        lower, upper = self.estimate.bounds or (value, value)
        if lower < 0 or upper > 1:
            raise ValueError("population fractions and bounds must lie in [0, 1]")


@dataclass(frozen=True)
class StatePopulationShift(CitedResult):
    """The treated-minus-reference shift with its inputs and direction."""

    context: StatePopulationContext
    modulator: str
    reference: StatePopulation | None
    treated: StatePopulation | None
    change: ThermodynamicQuantity | None
    neutral_margin: float
    direction: _Direction


def _paired_change(context, modulator, observations, record_type, *, label):
    records = dict.fromkeys((None, modulator))
    for observation in observations:
        if not isinstance(observation, record_type):
            raise TypeError(
                f"{label} observations must be {record_type.__name__} instances"
            )
        if observation.context != context:
            raise ValueError(f"{label} observations must share the declared context")
        if observation.modulator not in records:
            raise ValueError("observation must use the reference or named modulator")
        if records[observation.modulator] is not None:
            raise ValueError(f"each {label} condition must have at most one estimate")
        records[observation.modulator] = observation

    reference, treated = records[None], records[modulator]
    difference = _difference(
        None if treated is None else treated.estimate,
        None if reference is None else reference.estimate,
    )
    change = (
        None
        if difference is None
        else ThermodynamicQuantity(difference.value, difference.unit, difference.bounds)
    )
    return reference, treated, change


def compare_state_populations(
    context: StatePopulationContext,
    *,
    modulator: str,
    observations: Iterable[StatePopulation],
    neutral_margin: float = 0.0,
) -> StatePopulationShift:
    """Compare an estimated state population before and after adding a modulator.

    Supply fractions of the same defined state and reference population with
    matched conditions. Use a null modulator for the reference and the named
    modulator for the treated condition. The context states the construct, state
    and population definition, relevant shared conditions and fixed probe, if
    present. Record the treatment exposure and estimate method in the provenance.

    Return treated minus reference. Optional enclosing bounds use interval
    subtraction across the two conditions. Direction is classified against a
    nonnegative margin in fraction units. Incomplete inputs preserve each supplied
    observation. A point difference without bounds has unresolved direction.
    """
    if not isinstance(context, StatePopulationContext):
        raise TypeError("population comparison requires a StatePopulationContext")
    _text(modulator, "modulator")
    if context.probe == modulator:
        raise ValueError("the fixed probe and modulator must be distinct")
    margin = _neutral_margin(neutral_margin)
    if margin > 1:
        raise ValueError("population margins must lie in [0, 1]")

    reference, treated, change = _paired_change(
        context, modulator, observations, StatePopulation, label="population"
    )
    sources = data_sources((reference, treated), RATE_SOURCES)
    return StatePopulationShift(
        context,
        modulator,
        reference,
        treated,
        change,
        margin,
        _direction(change, margin),
        attribution=record("compare_state_populations", sources=sources)
        if sources
        else {},
    )
