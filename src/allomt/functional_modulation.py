"""Characterize context-specific changes in a probe's functional response."""

from dataclasses import dataclass
from math import isfinite
from numbers import Real
from typing import Literal

_CONDITIONS = ("basal", "probe_only", "intervention_only", "combined")
_EFFECT_CONDITIONS = {
    "probe_effect": ("basal", "probe_only"),
    "intervention_effect": ("basal", "intervention_only"),
    "intervention_at_fixed_probe": ("probe_only", "combined"),
    "probe_effect_with_intervention": ("intervention_only", "combined"),
    "modulation": _CONDITIONS,
}


def _text(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty string")


def _finite(value, name):
    if isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    return float(value)


def _neutral_margin(value):
    margin = _finite(value, "neutral margin")
    if margin < 0:
        raise ValueError("neutral margin must be nonnegative")
    return margin


def _enclosing_bounds(value, bounds, label):
    if bounds is None:
        return None
    lower, upper = (_finite(bound, f"{label} bound") for bound in bounds)
    if not lower <= value <= upper:
        raise ValueError(f"{label} bounds must enclose the value")
    return lower, upper


@dataclass(frozen=True)
class FunctionalAssay:
    """A declared probe and intervention comparison on one functional scale."""

    target: str
    endpoint: str
    probe: str
    intervention: str
    conditions: str
    unit: str
    site_id: str | None = None

    def __post_init__(self):
        for name in (
            "target",
            "endpoint",
            "probe",
            "intervention",
            "conditions",
            "unit",
        ):
            _text(getattr(self, name), name)
        if self.site_id is not None:
            _text(self.site_id, "site_id")


@dataclass(frozen=True)
class FunctionalReadout:
    """One observation with its unit, provenance and optional enclosing bounds."""

    value: float
    unit: str
    provenance: str
    bounds: tuple[float, float] | None = None

    def __post_init__(self):
        _text(self.unit, "readout unit")
        _text(self.provenance, "readout provenance")
        value = _finite(self.value, "readout value")
        object.__setattr__(self, "value", value)
        object.__setattr__(
            self, "bounds", _enclosing_bounds(value, self.bounds, "readout")
        )


@dataclass(frozen=True)
class FunctionalChange:
    """A contrast on the assay's original additive scale."""

    value: float
    unit: str
    bounds: tuple[float, float] | None


@dataclass(frozen=True)
class FunctionalModulation:
    """Four assay conditions and their probe-dependent functional contrast."""

    assay: FunctionalAssay
    basal: FunctionalReadout | None
    probe_only: FunctionalReadout | None
    intervention_only: FunctionalReadout | None
    combined: FunctionalReadout | None
    intervention_effect: FunctionalChange | None
    probe_effect: FunctionalChange | None
    probe_effect_with_intervention: FunctionalChange | None
    modulation: FunctionalChange | None
    neutral_margin: float
    direction: Literal[
        "increased", "decreased", "within_margin", "unresolved", "missing_conditions"
    ]

    @property
    def intervention_at_fixed_probe(self) -> FunctionalChange | None:
        """Change on adding the intervention while the probe is present."""
        return _difference(self.combined, self.probe_only)


def _difference(after, before):
    if after is None or before is None:
        return None
    bounds = None
    if after.bounds is not None and before.bounds is not None:
        bounds = (
            _finite(after.bounds[0] - before.bounds[1], "contrast lower bound"),
            _finite(after.bounds[1] - before.bounds[0], "contrast upper bound"),
        )
    return FunctionalChange(
        _finite(after.value - before.value, "contrast value"), after.unit, bounds
    )


def _direction(modulation, margin):
    if modulation is None:
        return "missing_conditions"
    if modulation.bounds is None:
        return "unresolved"
    lower, upper = modulation.bounds
    if lower > margin:
        return "increased"
    if upper < -margin:
        return "decreased"
    if lower >= -margin and upper <= margin:
        return "within_margin"
    return "unresolved"


def assess_functional_modulation(
    assay: FunctionalAssay,
    *,
    basal: FunctionalReadout | None,
    probe_only: FunctionalReadout | None,
    intervention_only: FunctionalReadout | None,
    combined: FunctionalReadout | None,
    neutral_margin: float,
) -> FunctionalModulation:
    """Assess how an intervention changes the signed effect of a fixed probe.

    Supply matched observations on the same additive endpoint scale and unit.
    The assay identifies the target, probe and intervention, including their
    levels and shared conditions. The contrast is ``(combined - intervention_only)
    - (probe_only - basal)``. Its sign refers to the declared endpoint.

    A positive contrast shifts the signed probe response upward. Interpret its
    direction in the context of that readout, probe and assay. The contrast
    measures deviation from additivity at the tested conditions.

    Optional input bounds must jointly enclose the four readouts for the caller's
    uncertainty interpretation. The operation propagates them by interval
    subtraction. ``neutral_margin`` is a nonnegative tolerance in ``assay.unit``.
    The entire resulting range determines the direction; a point estimate alone
    leaves it unresolved. Use ``None`` for an unavailable condition.
    """
    margin = _neutral_margin(neutral_margin)
    for readout in (basal, probe_only, intervention_only, combined):
        if readout is not None and readout.unit != assay.unit:
            raise ValueError("all readouts must use the declared assay unit")

    intervention_effect = _difference(intervention_only, basal)
    probe_effect = _difference(probe_only, basal)
    treated_probe_effect = _difference(combined, intervention_only)
    modulation = _difference(treated_probe_effect, probe_effect)
    return FunctionalModulation(
        assay=assay,
        basal=basal,
        probe_only=probe_only,
        intervention_only=intervention_only,
        combined=combined,
        intervention_effect=intervention_effect,
        probe_effect=probe_effect,
        probe_effect_with_intervention=treated_probe_effect,
        modulation=modulation,
        neutral_margin=margin,
        direction=_direction(modulation, margin),
    )
