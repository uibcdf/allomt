"""Assess probe and intervention effects at measured concentration pairs."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, replace

from .functional_modulation import (
    _CONDITIONS,
    FunctionalAssay,
    FunctionalModulation,
    FunctionalReadout,
    _finite,
    _text,
    assess_functional_modulation,
)
from .functional_replicates import (
    FunctionalExperiment,
    PairedFunctionalModulation,
    _BoundsEstimator,
    assess_paired_functional_modulation,
)


def _concentration(value, role):
    concentration = _finite(value, f"{role} concentration")
    if concentration < 0:
        raise ValueError(f"{role} concentration must be nonnegative")
    return concentration


def _dose_label(ligand, concentration, unit):
    return f"{ligand} at {concentration} {unit}"


def _assay_at_dose(assay, probe, intervention, concentration_unit):
    return replace(
        assay,
        probe=_dose_label(assay.probe, probe, concentration_unit),
        intervention=_dose_label(assay.intervention, intervention, concentration_unit),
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
    result: FunctionalModulation | PairedFunctionalModulation

    @property
    def missing_conditions(self) -> tuple[str, ...]:
        """Return the names of the unavailable observations for this pair."""
        if isinstance(self.result, PairedFunctionalModulation):
            return self.result.missing_conditions
        return tuple(name for name in _CONDITIONS if getattr(self.result, name) is None)


@dataclass(frozen=True)
class FunctionalDoseProfile:
    """Observed dose comparisons on a single endpoint and normalization scale."""

    assay: FunctionalAssay
    concentration_unit: str
    comparisons: tuple[FunctionalDoseComparison, ...]


def _requested_pairs(dose_pairs):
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
    return requested


def _readout_pair(observation, unit):
    if not isinstance(observation, FunctionalDoseReadout):
        raise TypeError("observations must be FunctionalDoseReadout records")
    if observation.readout.unit != unit:
        raise ValueError("all readouts must use the declared assay unit")
    return observation.probe_concentration, observation.intervention_concentration


def _arms_at_dose(by_dose, probe, intervention, missing=None):
    return {
        "basal": by_dose.get((0, 0), missing),
        "probe_only": by_dose.get((probe, 0), missing),
        "intervention_only": by_dose.get((0, intervention), missing),
        "combined": by_dose.get((probe, intervention), missing),
    }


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
    requested = _requested_pairs(dose_pairs)

    by_dose = {}
    for observation in observations:
        pair = _readout_pair(observation, assay.unit)
        if pair in by_dose:
            raise ValueError(f"multiple readouts at dose pair {pair}")
        by_dose[pair] = observation.readout

    comparisons = []
    for probe, intervention in requested:
        result = assess_functional_modulation(
            _assay_at_dose(assay, probe, intervention, concentration_unit),
            neutral_margin=neutral_margin,
            **_arms_at_dose(by_dose, probe, intervention),
        )
        comparisons.append(FunctionalDoseComparison(probe, intervention, result))
    return FunctionalDoseProfile(assay, concentration_unit, tuple(comparisons))


def assess_paired_functional_dose_profile(
    assay: FunctionalAssay,
    *,
    experiments: Mapping[str, Iterable[FunctionalDoseReadout]],
    dose_pairs: Iterable[tuple[float, float]],
    concentration_unit: str,
    neutral_margin: float,
    estimate_bounds: _BoundsEstimator | None = None,
) -> FunctionalDoseProfile:
    """Build a measured dose profile from per-experiment technical readings.

    Each key denotes an independent experiment. Repeated readings at the
    same dose pair within a key are technical replicates. Use exact positive
    requested pairs and zero for an absent ligand. The appropriate control
    arms are matched within each experiment. Each dose result is a
    `PairedFunctionalModulation`. The optional estimator follows
    `assess_paired_functional_modulation` and receives block-level effects.
    """
    _text(concentration_unit, "concentration unit")
    requested = _requested_pairs(dose_pairs)
    by_experiment = {}
    for identifier, observations in experiments.items():
        _text(identifier, "experiment ID")
        by_dose = {}
        for observation in observations:
            pair = _readout_pair(observation, assay.unit)
            reading = observation.readout
            if reading.bounds is not None:
                raise ValueError(
                    "paired experiments require point readings in each arm"
                )
            by_dose.setdefault(pair, []).append(reading)
        by_experiment[identifier] = by_dose

    comparisons = []
    for probe, intervention in requested:
        blocks = (
            FunctionalExperiment(
                identifier, **_arms_at_dose(by_dose, probe, intervention, missing=())
            )
            for identifier, by_dose in by_experiment.items()
        )
        result = assess_paired_functional_modulation(
            _assay_at_dose(assay, probe, intervention, concentration_unit),
            experiments=blocks,
            neutral_margin=neutral_margin,
            estimate_bounds=estimate_bounds,
        )
        comparisons.append(FunctionalDoseComparison(probe, intervention, result))
    return FunctionalDoseProfile(assay, concentration_unit, tuple(comparisons))
