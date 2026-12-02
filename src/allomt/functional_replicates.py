"""Estimate functional effects within independent experimental blocks."""

from collections.abc import Callable, Iterable
from dataclasses import dataclass
from statistics import fmean

from .functional_modulation import (
    _CONDITIONS,
    _EFFECT_CONDITIONS,
    FunctionalAssay,
    FunctionalChange,
    FunctionalReadout,
    _direction,
    _enclosing_bounds,
    _finite,
    _neutral_margin,
    _text,
    assess_functional_modulation,
)

_BoundsEstimator = Callable[[str, tuple[float, ...]], tuple[float, float] | None]


@dataclass(frozen=True)
class FunctionalExperiment:
    """One independent block with technical readings in its measured arms."""

    experiment_id: str
    basal: tuple[FunctionalReadout, ...] = ()
    probe_only: tuple[FunctionalReadout, ...] = ()
    intervention_only: tuple[FunctionalReadout, ...] = ()
    combined: tuple[FunctionalReadout, ...] = ()

    def __post_init__(self):
        _text(self.experiment_id, "experiment ID")
        for condition in _CONDITIONS:
            rows = tuple(getattr(self, condition))
            if any(not isinstance(row, FunctionalReadout) for row in rows):
                raise TypeError(
                    "each experiment arm must contain FunctionalReadout records"
                )
            if any(row.bounds is not None for row in rows):
                raise ValueError(
                    "paired experiments require point readings in each arm"
                )
            object.__setattr__(self, condition, rows)


@dataclass(frozen=True)
class PairedFunctionalEffect:
    """Effect estimate with contributing block values and excluded block arms."""

    change: FunctionalChange | None
    experiment_values: dict[str, float]
    excluded_experiments: dict[str, tuple[str, ...]]
    missing_conditions: tuple[str, ...]


@dataclass(frozen=True)
class PairedFunctionalModulation:
    """Measured effects computed on the matched blocks available for each effect."""

    assay: FunctionalAssay
    experiments: tuple[FunctionalExperiment, ...]
    effects: dict[str, PairedFunctionalEffect]
    missing_conditions: tuple[str, ...]
    neutral_margin: float

    @property
    def modulation(self) -> FunctionalChange | None:
        """Return the four-arm modulation contrast when matched blocks support it."""
        return self.effects["modulation"].change

    @property
    def direction(self) -> str:
        """Return the direction of the four-arm contrast with available bounds."""
        if self.modulation is None and not self.missing_conditions:
            return "missing_paired_experiments"
        return _direction(self.modulation, self.neutral_margin)


def _block_result(assay, experiment, margin):
    means = {}
    for condition in _CONDITIONS:
        readings = getattr(experiment, condition)
        if any(row.unit != assay.unit for row in readings):
            raise ValueError("all readings must use the declared assay unit")
        means[condition] = (
            FunctionalReadout(
                fmean(row.value for row in readings),
                assay.unit,
                f"mean of {len(readings)} {condition} readings in {experiment.experiment_id}",
            )
            if readings
            else None
        )
    return assess_functional_modulation(assay, neutral_margin=margin, **means)


def assess_paired_functional_modulation(
    assay: FunctionalAssay,
    *,
    experiments: Iterable[FunctionalExperiment],
    neutral_margin: float,
    estimate_bounds: _BoundsEstimator | None = None,
) -> PairedFunctionalModulation:
    """Average technical readings by arm and calculate contrasts within blocks.

    Each experiment ID denotes one independent experimental unit. Provide
    observations on the declared additive assay scale. Empty arms mark
    unavailable controls. Each effect uses only blocks containing all its
    required arms and weights those blocks equally. The two-arm intervention
    effect at fixed probe is combined minus probe alone. The net modulation
    contrast requires all four arms.

    An optional estimator receives the effect name and the ordered values
    from contributing blocks when at least two blocks are available. It may
    return enclosing bounds or None. Joint inference across effects or
    contexts requires a caller-calibrated interval family. Each effect
    retains measured values, excluded blocks and arms absent throughout.
    """
    margin = _neutral_margin(neutral_margin)
    experiments = tuple(experiments)
    blocks = {}
    for experiment in experiments:
        if not isinstance(experiment, FunctionalExperiment):
            raise TypeError("experiments must be FunctionalExperiment records")
        identifier = experiment.experiment_id
        if identifier in blocks:
            raise ValueError(f"duplicate experiment ID {identifier!r}")
        blocks[identifier] = _block_result(assay, experiment, margin)

    absent = tuple(
        name
        for name in _CONDITIONS
        if all(getattr(block, name) is None for block in blocks.values())
    )
    effects = {}
    for effect, required in _EFFECT_CONDITIONS.items():
        values, excluded = {}, {}
        for identifier, block in blocks.items():
            change = getattr(block, effect)
            if change is None:
                excluded[identifier] = tuple(
                    name for name in required if getattr(block, name) is None
                )
            else:
                values[identifier] = change.value
        estimate = None
        if values:
            samples = tuple(values.values())
            point = _finite(fmean(samples), "paired effect")
            bounds = (
                estimate_bounds(effect, samples)
                if estimate_bounds is not None and len(samples) >= 2
                else None
            )
            estimate = FunctionalChange(
                point, assay.unit, _enclosing_bounds(point, bounds, "effect")
            )
        effects[effect] = PairedFunctionalEffect(
            estimate,
            values,
            excluded,
            tuple(name for name in required if name in absent),
        )
    return PairedFunctionalModulation(assay, experiments, effects, absent, margin)
