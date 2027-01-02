"""Evaluate loss changes for paired forecasts on independent held-out blocks."""

from dataclasses import dataclass
from math import fsum

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import BOOTSTRAP
from .functional_modulation import _finite, _text
from .functional_prediction import _paired_gain_bootstrap


@dataclass(frozen=True)
class PairedLossBlock:
    """Two comparable average losses on the same original experimental unit."""

    block_id: str
    baseline_loss: float
    proposed_loss: float
    provenance: str

    def __post_init__(self):
        _text(self.block_id, "original block ID")
        _text(self.provenance, "provenance")
        for name in ("baseline_loss", "proposed_loss"):
            loss = _finite(getattr(self, name), name)
            if loss < 0:
                raise ValueError("losses must be nonnegative")
            object.__setattr__(self, name, loss)


@dataclass(frozen=True)
class PairedBlockLossGain(CitedResult):
    endpoint: str
    unit: str
    independence: str
    blocks: tuple[PairedLossBlock, ...]
    gains: tuple[float, ...]
    mean_gain: float
    interval: tuple[float, float] | None
    confidence: float
    draws: int
    resampling: str
    seed: int


def assess_paired_block_loss_gain(
    blocks, *, endpoint, unit, independence, confidence=0.95, max_draws=4096, seed=0
):
    """Summarize baseline loss minus proposed loss, weighting original blocks equally.

    Only comparable finite losses on the same held-out observations are
    admissible. Average any dependent rows within a block before supplying
    them here. The bootstrap treats block gains as exchangeable and conditions
    on fixed forecasts. It does not account for fitted-model uncertainty.
    """
    _text(endpoint, "held-out endpoint")
    _text(unit, "loss unit")
    _text(independence, "block independence assumption")
    blocks = _sequence(blocks, "paired loss blocks")
    if not blocks or any(not isinstance(b, PairedLossBlock) for b in blocks):
        raise ValueError("supply nonempty PairedLossBlock records")
    if len({b.block_id for b in blocks}) != len(blocks):
        raise ValueError("original block IDs must be unique")
    confidence = _finite(confidence, "confidence")
    if not 0 < confidence < 1:
        raise ValueError("confidence must lie strictly between zero and one")
    if type(max_draws) is not int or max_draws < 2 or type(seed) is not int:
        raise ValueError("max_draws must be at least two and seed must be an integer")
    gains = tuple(b.baseline_loss - b.proposed_loss for b in blocks)
    interval, draws, mode = _paired_gain_bootstrap(
        gains, confidence=confidence, max_draws=max_draws, seed=seed
    )
    criteria = (
        (
            (
                BOOTSTRAP,
                "paired held-out date or experiment block bootstrap of frozen loss differences",
            ),
        )
        if draws
        else ()
    )
    return PairedBlockLossGain(
        endpoint,
        unit,
        independence,
        blocks,
        gains,
        fsum(x / len(gains) for x in gains),
        interval,
        confidence,
        draws,
        mode,
        seed,
        attribution=record("assess_paired_block_loss_gain", *criteria),
    )
