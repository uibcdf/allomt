"""Compare a redistribution-only assembly forecast with matched function."""

from dataclasses import dataclass

from .assembly_contrast_bounds import BoundedAssemblyContrast
from .assembly_function import AssemblyFunctionalContrast
from .conformational_design import EvidenceMatch, _match
from .functional_modulation import (
    FunctionalChange,
    _difference,
    _finite,
    _neutral_margin,
)


@dataclass(frozen=True)
class AssemblyModelCheck:
    prediction: BoundedAssemblyContrast
    observed: AssemblyFunctionalContrast
    match: EvidenceMatch
    change: FunctionalChange | None
    tolerance: float
    point_gap: float | None
    interval_gap: float | None
    point_status: str
    bounded_status: str


def _gap(first, second):
    return _finite(max(0.0, first[0] - second[1], second[0] - first[1]), "activity gap")


def check_assembly_activity_contrast(prediction, observed, *, tolerance):
    """Check whether observed function can fit the declared redistribution model.

    Match the physical pool, endpoint, units, conditions and ordered exposures.
    Score the point and the enclosing observation interval separately. A gap
    beyond the explicit tolerance falsifies compatibility under the supplied
    model and bounds. Overlap is possible compatibility with invariant state
    activity. It does not identify the model or the actual activity parameters.
    """
    if not isinstance(prediction, BoundedAssemblyContrast):
        raise TypeError("supply a BoundedAssemblyContrast")
    if not isinstance(observed, AssemblyFunctionalContrast):
        raise TypeError("supply an AssemblyFunctionalContrast")
    tolerance = _neutral_margin(tolerance)
    context_fields = (
        "target",
        "conditions",
        "endpoint",
        "unit",
        "basis",
        "normalization",
    )
    expected = {
        name: getattr(prediction.reference.context, name) for name in context_fields
    }
    actual = {name: getattr(observed.context, name) for name in context_fields}
    expected.update(
        reference_exposures=prediction.reference.exposures,
        treated_exposures=prediction.intervention.exposures,
    )
    actual.update(
        reference_exposures=observed.reference_exposures,
        treated_exposures=observed.treated_exposures,
    )
    missing = tuple(
        name for name in ("reference", "treated") if getattr(observed, name) is None
    )
    match = _match(expected, actual, missing)
    change = (
        _difference(observed.treated, observed.reference)
        if match.status == "compatible"
        else None
    )
    if match.status != "compatible" or prediction.change_bounds is None:
        status = match.status if match.status != "compatible" else "model_unresolved"
        return AssemblyModelCheck(
            prediction, observed, match, change, tolerance, None, None, status, status
        )
    point_gap = _gap((change.value, change.value), prediction.change_bounds)
    interval_gap = (
        None if change.bounds is None else _gap(change.bounds, prediction.change_bounds)
    )
    return AssemblyModelCheck(
        prediction,
        observed,
        match,
        change,
        tolerance,
        point_gap,
        interval_gap,
        "incompatible" if point_gap > tolerance else "compatible",
        "missing_observation_bounds"
        if interval_gap is None
        else "incompatible"
        if interval_gap > tolerance
        else "compatible",
    )
