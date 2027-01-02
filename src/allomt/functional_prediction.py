"""Paired independent-block assessment of functional prediction benefit."""

from dataclasses import dataclass
from itertools import product
from math import fsum
from random import Random

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import BOOTSTRAP
from .functional_modulation import FunctionalReadout, _finite, _neutral_margin, _text


@dataclass(frozen=True)
class FunctionalPredictionBlock:
    """One independent test block with observed and two frozen predicted means.

    The baseline and proposed prediction refer to the same held-out endpoint.
    Bounds on individual readouts are retained but not resampled by this test.
    """

    block_id: str
    observed: FunctionalReadout
    baseline: FunctionalReadout
    predicted: FunctionalReadout

    def __post_init__(self):
        _text(self.block_id, "block ID")
        rows = (self.observed, self.baseline, self.predicted)
        if any(not isinstance(row, FunctionalReadout) for row in rows):
            raise TypeError("supply FunctionalReadout records")
        if len({row.unit for row in rows}) != 1:
            raise ValueError(
                "paired observations and predictions must use the same unit"
            )


@dataclass(frozen=True)
class FunctionalPredictionGain(CitedResult):
    """Reduction in mean absolute error, conditional on the frozen predictions."""

    endpoint: str
    independence: str
    blocks: tuple[FunctionalPredictionBlock, ...]
    unit: str
    block_gains: tuple[float, ...]
    mean_gain: float
    percentile_interval: tuple[float, float] | None
    confidence: float
    minimum_gain: float
    useful_gain: bool | None
    resampling: str
    draws: int
    seed: int


def _quantile(values, probability):
    position = (len(values) - 1) * probability
    lower = int(position)
    upper = min(lower + 1, len(values) - 1)
    fraction = position - lower
    return fsum(((1 - fraction) * values[lower], fraction * values[upper]))


def _paired_gain_bootstrap(gains, *, confidence, max_draws, seed):
    count = len(gains)
    if count == 1:
        return None, 0, "single_block"
    total = 1
    for _ in range(count):
        total *= count
        if total > max_draws:
            break
    rng = Random(seed)
    exact = total <= max_draws
    indices = (
        product(range(count), repeat=count)
        if exact
        else (
            tuple(rng.randrange(count) for _ in range(count)) for _ in range(max_draws)
        )
    )
    samples = sorted(fsum(gains[i] / count for i in draw) for draw in indices)
    tail = (1 - confidence) / 2
    return (
        (_quantile(samples, tail), _quantile(samples, 1 - tail)),
        len(samples),
        "exact" if exact else "monte_carlo",
    )


def assess_functional_prediction_gain(
    blocks,
    *,
    endpoint,
    independence,
    minimum_gain=0.0,
    confidence=0.95,
    max_draws=4096,
    seed=0,
) -> FunctionalPredictionGain:
    """Bootstrap paired gains, sampling caller-declared independent blocks.

    Gain is ``abs(observed-baseline) - abs(observed-predicted)`` in the endpoint
    unit. Every independent block gets equal weight and all three values travel
    together. Enumerate all ordered resamples when they fit the draw budget;
    otherwise use a seeded Monte Carlo bootstrap. A single block cannot resolve
    uncertainty. Require the lower percentile endpoint to exceed minimum gain.

    This assesses test-block variability conditional on fixed training results;
    it does not resample training fits, readout uncertainty, shared controls or
    correlated blocks. The caller must explicitly justify the independent unit.
    """
    _text(endpoint, "endpoint")
    _text(independence, "independent block declaration")
    blocks = _sequence(blocks, "prediction blocks")
    if not blocks or any(
        not isinstance(row, FunctionalPredictionBlock) for row in blocks
    ):
        raise TypeError("supply nonempty FunctionalPredictionBlock records")
    if len({row.block_id for row in blocks}) != len(blocks):
        raise ValueError("block IDs must be unique")
    if len({row.observed.unit for row in blocks}) != 1:
        raise ValueError("all blocks must use one endpoint unit")
    minimum = _neutral_margin(minimum_gain)
    confidence = _finite(confidence, "confidence")
    if not 0 < confidence < 1:
        raise ValueError("confidence must lie strictly between zero and one")
    if type(max_draws) is not int or max_draws < 2:
        raise ValueError("max_draws must be an integer of at least two")
    if type(seed) is not int:
        raise ValueError("seed must be an integer")
    gains = tuple(
        _finite(
            abs(r.observed.value - r.baseline.value)
            - abs(r.observed.value - r.predicted.value),
            "prediction gain",
        )
        for r in blocks
    )
    count = len(blocks)
    mean = fsum(value / count for value in gains)
    interval, draws, mode = _paired_gain_bootstrap(
        gains, confidence=confidence, max_draws=max_draws, seed=seed
    )
    useful = interval[0] > minimum if interval is not None else None
    credit = (
        record(
            "assess_functional_prediction_gain",
            (BOOTSTRAP, "paired independent test-block bootstrap"),
        )
        if draws
        else {}
    )
    return FunctionalPredictionGain(
        endpoint,
        independence,
        blocks,
        blocks[0].observed.unit,
        gains,
        mean,
        interval,
        confidence,
        minimum,
        useful,
        mode,
        draws,
        seed,
        attribution=credit,
    )
