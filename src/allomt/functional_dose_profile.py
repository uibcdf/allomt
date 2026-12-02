"""Assess probe and intervention effects at measured concentration pairs."""

from collections.abc import Iterable
from dataclasses import dataclass, replace

from .functional_modulation import (
    FunctionalAssay,
    FunctionalModulation,
    FunctionalReadout,
    _finite,
    _text,
    assess_functional_modulation,
)

_CONDITIONS = ("basal", "probe_only", "intervention_only", "combined")


def _concentration(value, role):
    concentration = _finite(value, f"{role} concentration")
    if concentration < 0:
        raise ValueError(f"{role} concentration must be nonnegative")
    return concentration


def _assay_at_dose(assay, probe, intervention, concentration_unit):
    return replace(
        assay,
        probe=f"{assay.probe} at {probe} {concentration_unit}",
        intervention=f"{assay.intervention} at {intervention} {concentration_unit}",
    )


@dataclass(frozen=True)
class FunctionalDoseReadout:
    """One assay readout at concentrations in the declared profile unit."""

    probe_concentration: float
    intervention_concentration: float
    readout: FunctionalReadout

    def __post_init__(self):
        for role in ("probe", "intervention"):
            field = f"{role}_concentration"
            object.__setattr__(self, field, _concentration(getattr(self, field), role))
        if not isinstance(self.readout, FunctionalReadout):
            raise TypeError("each dose readout must contain a FunctionalReadout")


@dataclass(frozen=True)
class FunctionalDoseComparison:
    """A fixed-dose contrast with structured concentrations."""

    probe_concentration: float
    intervention_concentration: float
    result: FunctionalModulation

    @property
    def missing_conditions(self) -> tuple[str, ...]:
        """Return the names of the unavailable observations for this pair."""
        return tuple(name for name in _CONDITIONS if getattr(self.result, name) is None)


@dataclass(frozen=True)
class FunctionalDoseProfile:
    """Observed dose comparisons on a single endpoint and normalization scale."""

    assay: FunctionalAssay
    concentration_unit: str
    comparisons: tuple[FunctionalDoseComparison, ...]


def assess_functional_dose_profile(
    assay: FunctionalAssay,
    *,
    observations: Iterable[FunctionalDoseReadout],
    dose_pairs: Iterable[tuple[float, float]],
    concentration_unit: str,
    neutral_margin: float,
) -> FunctionalDoseProfile:
    """Assess declared concentration pairs using their exact matched controls.

    Identify the probe and intervention in `assay` and record the shared
    endpoint, normalization and other assay conditions. Express both
    concentration axes in one explicit unit. Zero marks absence of that
    ligand. Supply one readout or already summarized value per measured pair.

    Request distinct pairs with two positive concentrations. For a pair
    `(p, i)`, use observations at `(0, 0)`, `(p, 0)`, `(0, i)` and `(p, i)`.
    Keys match exactly after intake. Omitted observations remain missing and
    any supported partial effects are retained. The results keep the request
    order and each fixed-dose assay identifies its probe and intervention levels.

    Bounds follow `assess_functional_modulation`. For simultaneous
    interpretation across the profile, the supplied bounds must jointly cover
    the observations contributing to those comparisons. The margin uses the
    assay endpoint unit.
    """
    _text(concentration_unit, "concentration unit")
    requested = tuple(
        (_concentration(probe, "probe"), _concentration(intervention, "intervention"))
        for probe, intervention in dose_pairs
    )
    if not requested or any(
        probe == 0 or intervention == 0 for probe, intervention in requested
    ):
        raise ValueError(
            "request at least one dose pair with both concentrations positive"
        )
    if len(set(requested)) != len(requested):
        raise ValueError("requested dose pairs must be distinct")

    by_dose = {}
    for observation in observations:
        if not isinstance(observation, FunctionalDoseReadout):
            raise TypeError("observations must be FunctionalDoseReadout records")
        pair = observation.probe_concentration, observation.intervention_concentration
        if pair in by_dose:
            raise ValueError(f"multiple readouts at dose pair {pair}")
        if observation.readout.unit != assay.unit:
            raise ValueError("all readouts must use the declared assay unit")
        by_dose[pair] = observation.readout

    comparisons = []
    for probe, intervention in requested:
        result = assess_functional_modulation(
            _assay_at_dose(assay, probe, intervention, concentration_unit),
            basal=by_dose.get((0, 0)),
            probe_only=by_dose.get((probe, 0)),
            intervention_only=by_dose.get((0, intervention)),
            combined=by_dose.get((probe, intervention)),
            neutral_margin=neutral_margin,
        )
        comparisons.append(FunctionalDoseComparison(probe, intervention, result))
    return FunctionalDoseProfile(assay, concentration_unit, tuple(comparisons))
