"""Test assembly redistribution against a supplied functional contrast."""

from dataclasses import dataclass
from math import fsum
from typing import Literal

from .assembly_distributions import AssemblyDistributionComparison, AssemblyState
from .conformational_design import EvidenceMatch, _match
from .functional_modulation import (
    FunctionalChange,
    FunctionalReadout,
    _difference,
    _direction,
    _finite,
    _neutral_margin,
    _text,
)

_Basis = Literal["particle_fraction", "subunit_fraction"]
_Status = Literal["within_margin", "outside_margin", "unresolved", "incompatible"]


@dataclass(frozen=True)
class AssemblyFunctionalContext:
    """An additive endpoint and the physical pool used to normalize it."""

    target: str
    conditions: str
    endpoint: str
    unit: str
    basis: _Basis
    normalization: str

    def __post_init__(self):
        for name in ("target", "conditions", "endpoint", "unit", "normalization"):
            _text(getattr(self, name), name)
        if self.basis not in ("particle_fraction", "subunit_fraction"):
            raise ValueError(
                "functional normalization requires a particle or subunit basis"
            )


def _readout_on_scale(readout, context):
    if not isinstance(readout, FunctionalReadout):
        raise TypeError("activity observations must be FunctionalReadout records")
    if readout.unit != context.unit:
        raise ValueError("activity observations must use the declared functional unit")


@dataclass(frozen=True)
class AssemblyFunctionalContrast:
    """Functional observations under two declared ordered exposure histories."""

    context: AssemblyFunctionalContext
    reference_exposures: tuple[str, ...]
    treated_exposures: tuple[str, ...]
    reference: FunctionalReadout | None
    treated: FunctionalReadout | None

    def __post_init__(self):
        for name in ("reference_exposures", "treated_exposures"):
            labels = getattr(self, name)
            if isinstance(labels, str):
                raise TypeError("exposures must be an ordered sequence of labels")
            labels = tuple(labels)
            for label in labels:
                _text(label, "exposure")
            object.__setattr__(self, name, labels)
        for readout in (self.reference, self.treated):
            if readout is not None:
                _readout_on_scale(readout, self.context)


@dataclass(frozen=True)
class AssemblyActivityModel:
    """Supplied per-state activities assumed invariant across the two exposures."""

    context: AssemblyFunctionalContext
    activities: tuple[tuple[AssemblyState, FunctionalReadout], ...]

    def __post_init__(self):
        activities = []
        identifiers = set()
        for state, readout in self.activities:
            if not isinstance(state, AssemblyState):
                raise TypeError("activity observations must identify an AssemblyState")
            if state.assembly_id in identifiers:
                raise ValueError("each assembly can have at most one model activity")
            _readout_on_scale(readout, self.context)
            identifiers.add(state.assembly_id)
            activities.append((state, readout))
        object.__setattr__(self, "activities", tuple(activities))


@dataclass(frozen=True)
class AssemblyFunctionAssessment:
    """Observed change, model prediction and residual for a matched contrast."""

    assembly: AssemblyDistributionComparison
    observed: AssemblyFunctionalContrast | None
    model: AssemblyActivityModel | None
    functional_match: EvidenceMatch
    model_match: EvidenceMatch
    observed_change: FunctionalChange | None
    predicted_change: FunctionalChange | None
    residual: FunctionalChange | None
    residual_margin: float
    status: _Status


def _functional_match(assembly, observed, model):
    if observed is None:
        return EvidenceMatch("missing")
    context = assembly.reference.context
    expected = {
        "target": context.target,
        "conditions": context.conditions,
        "reference_exposures": assembly.reference.exposures,
        "treated_exposures": assembly.treated.exposures,
    }
    actual = {
        "target": observed.context.target,
        "conditions": observed.context.conditions,
        "reference_exposures": observed.reference_exposures,
        "treated_exposures": observed.treated_exposures,
    }
    if model is not None:
        for name in ("endpoint", "unit", "basis", "normalization"):
            expected[name] = getattr(model.context, name)
            actual[name] = getattr(observed.context, name)
    missing = tuple(
        f"{key}_readout"
        for key in ("reference", "treated")
        if getattr(observed, key) is None
    )
    return _match(expected, actual, missing)


def _model_prediction(assembly, model):
    if model is None:
        return EvidenceMatch("missing"), None
    context = assembly.reference.context
    comparison_fields = ("target", "conditions", "basis", "normalization")
    states = set(context.states)
    activities = dict(model.activities)
    expected = {name: getattr(context, name) for name in comparison_fields}
    actual = {name: getattr(model.context, name) for name in comparison_fields}
    expected["assembly_states"] = True
    actual["assembly_states"] = activities.keys() <= states
    if assembly.total_variation is None:
        return _match(expected, actual, ("complete_distributions",)), None

    # Exact zero shifts make no contribution even without an activity estimate.
    changing = tuple(row for row in assembly.shifts if row.change.bounds != (0.0, 0.0))
    missing = tuple(
        f"activity:{row.state.assembly_id}"
        for row in changing
        if row.state not in activities
    )
    match = _match(expected, actual, missing)
    if match.status != "compatible":
        return match, None
    terms = tuple((row.change, activities[row.state]) for row in changing)
    return match, _weighted_change(terms, model.context.unit)


def _weighted_change(terms, unit):
    if not terms:
        return FunctionalChange(0.0, unit, (0.0, 0.0))
    # The normalized weights sum to the same total in both conditions.
    # Subtract one common constant to narrow otherwise independent bounds.
    rates = tuple(activity.value for _, activity in terms)
    origin = min(rates) / 2 + max(rates) / 2
    value = _finite(
        fsum(shift.value * (rate.value - origin) for shift, rate in terms),
        "assembly prediction",
    )
    if any(shift.bounds is None or rate.bounds is None for shift, rate in terms):
        return FunctionalChange(value, unit, None)
    extrema = []
    for shift, rate in terms:
        products = tuple(
            _finite(weight * (activity - origin), "assembly prediction bound")
            for weight in shift.bounds
            for activity in rate.bounds
        )
        extrema.append((min(products), max(products)))
    lower = _finite(fsum(lo for lo, _ in extrema), "assembly prediction lower bound")
    upper = _finite(fsum(hi for _, hi in extrema), "assembly prediction upper bound")
    return FunctionalChange(value, unit, (min(value, lower), max(value, upper)))


def assess_assembly_function(
    assembly: AssemblyDistributionComparison,
    *,
    observed: AssemblyFunctionalContrast | None = None,
    model: AssemblyActivityModel | None = None,
    residual_margin: float = 0.0,
) -> AssemblyFunctionAssessment:
    """Test an assembly-only model for an additive functional contrast.

    Predict the change as the sum of per-assembly activity times the change
    in its calibrated molecular fraction. The fixed activities and the
    functional observations must refer to the same normalized physical pool
    and additive endpoint. The model requires complete distributions for
    the same preparation. Uncalibrated signal fractions can be retained as
    evidence but cannot serve as mixture weights. Supply activities with
    bounds appropriate for joint interpretation across states.

    Both observed histories must match the assembly comparison for a
    residual. An independently usable observed contrast is retained across
    a mismatch, as is a prediction supported by the assembly and activity
    inputs. The residual is observed minus predicted. Classify its bounds
    against the inclusive margin in functional endpoint units.
    """
    if not isinstance(assembly, AssemblyDistributionComparison):
        raise TypeError("assembly evidence must be an AssemblyDistributionComparison")
    margin = _neutral_margin(residual_margin)
    functional_match = _functional_match(assembly, observed, model)
    model_match, prediction = _model_prediction(assembly, model)
    measurement = (
        None if observed is None else _difference(observed.treated, observed.reference)
    )
    residual = None
    if functional_match.status == model_match.status == "compatible":
        residual = _difference(measurement, prediction)
    status = "unresolved"
    if "incompatible" in (functional_match.status, model_match.status):
        status = "incompatible"
    else:
        direction = _direction(residual, margin)
        if direction in ("increased", "decreased"):
            status = "outside_margin"
        elif direction == "within_margin":
            status = "within_margin"
    return AssemblyFunctionAssessment(
        assembly,
        observed,
        model,
        functional_match,
        model_match,
        measurement,
        prediction,
        residual,
        margin,
        status,
    )
