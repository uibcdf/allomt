"""Compare supplied kinetics for a defined conformational state or transition."""

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Literal

from ._ackredit import CitedResult, record
from ._references import RATE_SOURCES, data_sources
from .functional_modulation import _direction, _neutral_margin, _text
from .state_population import StatePopulationContext, _Direction, _paired_change
from .thermodynamic_coupling import ThermodynamicQuantity, _fixed_quantity

_Endpoint = Literal["transition_rate", "mean_dwell_time"]
_UNITS = {"transition_rate": "1/s", "mean_dwell_time": "s"}


@dataclass(frozen=True)
class StateKineticContext:
    """Define a conformational kinetic endpoint and its molecular state context."""

    origin: StatePopulationContext
    endpoint: _Endpoint
    definition: str
    destination: StatePopulationContext | None = None

    def __post_init__(self):
        if not isinstance(self.origin, StatePopulationContext):
            raise TypeError("kinetic origin requires a StatePopulationContext")
        _text(self.endpoint, "kinetic endpoint")
        _text(self.definition, "kinetic endpoint definition")
        if self.endpoint == "transition_rate":
            if not isinstance(self.destination, StatePopulationContext):
                raise ValueError("a transition rate requires a destination state")
            if self.origin.state == self.destination.state:
                raise ValueError("the origin and destination states must be distinct")
            for field in ("target", "conditions", "probe", "temperature"):
                if getattr(self.origin, field) != getattr(self.destination, field):
                    raise ValueError(
                        "origin and destination must share the kinetic conditions"
                    )
        elif self.endpoint != "mean_dwell_time":
            raise ValueError("use a transition rate or mean dwell time")
        elif self.destination is not None:
            raise ValueError("supply one state for mean dwell time")


@dataclass(frozen=True)
class StateKineticEstimate:
    """A supplied estimate together with its condition and provenance."""

    context: StateKineticContext
    modulator: str | None
    estimate: ThermodynamicQuantity
    provenance: str
    derivation: str | None = None

    def __post_init__(self):
        if not isinstance(self.context, StateKineticContext):
            raise TypeError("kinetic estimate requires a StateKineticContext")
        if self.modulator is not None:
            _text(self.modulator, "modulator")
        _text(self.provenance, "kinetic estimate provenance")
        if self.derivation is not None:
            _text(self.derivation, "kinetic estimate derivation")
        if not isinstance(self.estimate, ThermodynamicQuantity):
            raise TypeError("kinetic estimate requires a ThermodynamicQuantity")
        unit = _UNITS[self.context.endpoint]
        if self.estimate.unit != unit:
            raise ValueError(f"{self.context.endpoint} must be supplied in {unit}")
        value = self.estimate.value
        lower = value if self.estimate.bounds is None else self.estimate.bounds[0]
        if lower < 0:
            raise ValueError("kinetic estimates and their bounds must be nonnegative")
        if self.context.endpoint == "mean_dwell_time" and value == 0:
            raise ValueError("mean dwell time must be strictly positive")


@dataclass(frozen=True)
class StateKineticShift(CitedResult):
    """Change in a supplied rate or dwell time after the intervention."""

    context: StateKineticContext
    modulator: str
    reference: StateKineticEstimate | None
    treated: StateKineticEstimate | None
    change: ThermodynamicQuantity | None
    neutral_margin: ThermodynamicQuantity
    direction: _Direction


def compare_state_kinetics(
    context: StateKineticContext,
    *,
    modulator: str,
    observations: Iterable[StateKineticEstimate],
    neutral_margin: ThermodynamicQuantity | None = None,
) -> StateKineticShift:
    """Compare matched rate or dwell estimates in treated and reference conditions.

    A rate identifies an ordered transition between two defined conformational
    states. A mean dwell time identifies the expected duration of a visit to one
    defined state until its next exit. Declare the estimand and relevant time
    and conditions consistently across the comparison. Use a null modulator at
    reference and the named intervention at treatment. Keep the source and any
    derivation with each estimate.

    The signed change is treated minus reference in 1/s or s. Optional jointly
    enclosing bounds are propagated by interval subtraction. The whole interval
    determines direction against a fixed nonnegative margin in the same unit.
    An available point difference without bounds retains unresolved direction.
    Missing estimates retain any available observation.
    """
    if not isinstance(context, StateKineticContext):
        raise TypeError("kinetic comparison requires a StateKineticContext")
    _text(modulator, "modulator")
    if context.origin.probe == modulator:
        raise ValueError("the fixed probe and modulator must be distinct")
    unit = _UNITS[context.endpoint]
    if neutral_margin is None:
        neutral_margin = ThermodynamicQuantity(0, unit)
    margin = _neutral_margin(_fixed_quantity(neutral_margin, unit, "neutral margin"))
    reference, treated, change = _paired_change(
        context, modulator, observations, StateKineticEstimate, label="kinetic"
    )
    sources = data_sources((reference, treated), RATE_SOURCES)
    return StateKineticShift(
        context,
        modulator,
        reference,
        treated,
        change,
        neutral_margin,
        _direction(change, margin),
        attribution=record("compare_state_kinetics", sources=sources)
        if sources
        else {},
    )
