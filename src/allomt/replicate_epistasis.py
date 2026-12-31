"""Preserve complete paired mutant cycles while resampling independent blocks."""

from dataclasses import dataclass
from itertools import product
from math import fsum
from random import Random

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import BOOTSTRAP, EPISTASIS
from .functional_modulation import _finite, _neutral_margin, _text
from .functional_mutation import FunctionalVariant, assess_mutation_epistasis
from .functional_prediction import _quantile


@dataclass(frozen=True)
class MutationCycleBlock:
    block_id: str
    reference: FunctionalVariant
    first: FunctionalVariant
    second: FunctionalVariant
    double: FunctionalVariant
    provenance: str

    def __post_init__(self):
        _text(self.block_id, "block ID")
        _text(self.provenance, "paired controls provenance")
        if any(
            not isinstance(getattr(self, name), FunctionalVariant)
            for name in ("reference", "first", "second", "double")
        ):
            raise TypeError("supply four FunctionalVariant records per block")


@dataclass(frozen=True)
class ReplicateEpistasis(CitedResult):
    blocks: tuple[MutationCycleBlock, ...]
    response: str
    independence: str
    status: str
    unit: str
    block_epistasis: tuple[float | None, ...]
    mean_epistasis: float | None
    percentile_interval: tuple[float, float] | None
    confidence: float
    neutral_margin: float
    direction: str
    resampling: str
    draws: int
    seed: int


def assess_replicate_epistasis(
    blocks,
    *,
    response="modulation",
    independence,
    neutral_margin,
    confidence=0.95,
    max_draws=4096,
    seed=0,
):
    """Average D-A-B+WT per paired block and bootstrap those complete cycles.

    Four arms share a control context inside a block. Blocks must be independent
    experimental units with no control reused across blocks; IDs alone cannot
    establish independence. All blocks get equal weight. Missing responses
    withhold the aggregate rather than silently selecting complete cases.
    Individual readout bounds are retained, not resampled as observations.
    The percentile interval concerns between-block sampling only, on the chosen
    response scale; it is not a universal mechanistic epistasis test.
    """
    blocks = _sequence(blocks, "mutant cycle blocks")
    if not blocks or any(not isinstance(b, MutationCycleBlock) for b in blocks):
        raise TypeError("supply nonempty MutationCycleBlock records")
    if len({b.block_id for b in blocks}) != len(blocks):
        raise ValueError("block IDs must be unique")
    _text(independence, "independent block declaration")
    margin = _neutral_margin(neutral_margin)
    confidence = _finite(confidence, "confidence")
    if not 0 < confidence < 1:
        raise ValueError("confidence must lie strictly between zero and one")
    if type(max_draws) is not int or max_draws < 2 or type(seed) is not int:
        raise ValueError("max_draws must be an integer >=2 and seed an integer")
    for block in blocks[1:]:
        for name in ("reference", "first", "second", "double"):
            a, b = getattr(blocks[0], name), getattr(block, name)
            if (a.reference_construct, a.modulation.assay.target, a.substitutions) != (
                b.reference_construct,
                b.modulation.assay.target,
                b.substitutions,
            ):
                raise ValueError("all blocks must describe the same exact mutant cycle")
            if a.modulation.assay != b.modulation.assay:
                raise ValueError("replicate blocks must share the same assay context")
    cycles = tuple(
        assess_mutation_epistasis(
            b.reference,
            b.first,
            b.second,
            b.double,
            neutral_margin=margin,
            response=response,
        )
        for b in blocks
    )
    values = tuple(None if c.epistasis is None else c.epistasis.value for c in cycles)
    unit = blocks[0].reference.modulation.assay.unit
    mean, interval, draws, mode, direction = (
        None,
        None,
        0,
        "not_resampled",
        "unresolved",
    )
    criteria = (
        [(EPISTASIS, "paired four-construct epistasis on a declared response scale")]
        if any(v is not None for v in values)
        else []
    )
    status = (
        "missing_conditions"
        if None in values
        else "single_block"
        if len(values) == 1
        else "estimated"
    )
    if None not in values:
        count = len(values)
        mean = _finite(fsum(v / count for v in values), "mean epistasis")
        if count > 1:
            total = 1
            for _ in values:
                total *= count
                if total > max_draws:
                    break
            rng = Random(seed)
            indices = (
                product(range(count), repeat=count)
                if total <= max_draws
                else (
                    tuple(rng.randrange(count) for _ in values)
                    for _ in range(max_draws)
                )
            )
            samples = sorted(fsum(values[i] / count for i in draw) for draw in indices)
            tail = (1 - confidence) / 2
            interval = (_quantile(samples, tail), _quantile(samples, 1 - tail))
            draws = len(samples)
            mode = "exact" if total <= max_draws else "monte_carlo"
            direction = (
                "positive"
                if interval[0] > margin
                else "negative"
                if interval[1] < -margin
                else "within_margin"
                if -margin <= interval[0] and interval[1] <= margin
                else "unresolved"
            )
            criteria.append(
                (BOOTSTRAP, "resample independent complete paired mutant-cycle blocks")
            )
    return ReplicateEpistasis(
        blocks,
        response,
        independence,
        status,
        unit,
        values,
        mean,
        interval,
        confidence,
        margin,
        direction,
        mode,
        draws,
        seed,
        attribution=record("assess_replicate_epistasis", *criteria),
    )
