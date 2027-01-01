"""Murphy's exact finite-sample vector partition for allostery forecasts."""

from dataclasses import dataclass
from math import fsum

from ._ackredit import CitedResult, record
from ._references import BRIER_PARTITION
from .experiment_forecasts import MechanismForecastAssessment


@dataclass(frozen=True)
class ForecastReliabilityGroup:
    probabilities: tuple[float, ...]
    block_ids: tuple[str, ...]
    observed_frequencies: tuple[float, ...]


@dataclass(frozen=True)
class MechanismForecastDecomposition(CitedResult):
    assessment: MechanismForecastAssessment
    forecast: str
    minimum_group_size: int
    groups: tuple[ForecastReliabilityGroup, ...]
    outcome_frequencies: tuple[float, ...]
    brier_score: float
    reliability: float
    resolution: float
    uncertainty: float
    closure_error: float
    sparse_groups: tuple[int, ...]
    status: str


def decompose_mechanism_forecast_quality(
    assessment, *, forecast="proposed", minimum_group_size=2
):
    """Partition Brier = reliability - resolution + uncertainty (Murphy, 1973).

    Group only identical probability vectors, not rounded bins; otherwise the
    three-term identity need not hold. Use the original multiclass sum convention
    and equal declared test-block weights from the received assessment. Singleton
    or small groups are retained and flagged, not evidence of reliable calibration.
    This is a descriptive partition on observed outcomes, with no uncertainty
    interval, latent mechanism label or claim of population calibration.
    """
    if not isinstance(assessment, MechanismForecastAssessment):
        raise TypeError("supply a MechanismForecastAssessment")
    if forecast not in ("proposed", "baseline"):
        raise ValueError("forecast must be proposed or baseline")
    if type(minimum_group_size) is not int or minimum_group_size < 2:
        raise ValueError("minimum_group_size must be an integer of at least two")
    buckets = {}
    for block in assessment.blocks:
        candidate = next(
            c
            for c in block.plan.candidates
            if c.measurement.measurement_id == block.observation.measurement_id
        )
        probabilities = (
            block.baseline
            if forecast == "baseline"
            else tuple(o.probability for o in candidate.outcomes)
        )
        realized = candidate.measurement.outcomes.index(block.observation.outcome)
        buckets.setdefault(probabilities, []).append((block.block_id, realized))
    n = len(assessment.blocks)
    if not n:
        raise ValueError("a forecast assessment must contain observations")
    width = len(next(iter(buckets)))
    frequencies = tuple(
        sum(realized == k for rows in buckets.values() for _, realized in rows) / n
        for k in range(width)
    )
    groups = tuple(
        ForecastReliabilityGroup(
            p,
            tuple(key for key, _ in rows),
            tuple(
                sum(realized == k for _, realized in rows) / len(rows)
                for k in range(width)
            ),
        )
        for p, rows in buckets.items()
    )
    reliability = fsum(
        len(g.block_ids)
        / n
        * fsum(
            (p - o) ** 2
            for p, o in zip(g.probabilities, g.observed_frequencies, strict=True)
        )
        for g in groups
    )
    resolution = fsum(
        len(g.block_ids)
        / n
        * fsum(
            (o - bar) ** 2
            for o, bar in zip(g.observed_frequencies, frequencies, strict=True)
        )
        for g in groups
    )
    uncertainty = fsum(p * (1 - p) for p in frequencies)
    brier = (
        assessment.mean_baseline_score
        if forecast == "baseline"
        else assessment.mean_forecast_score
    )
    error = brier - fsum((reliability, -resolution, uncertainty))
    if abs(error) > 1e-12:
        raise ArithmeticError(
            "forecast partition does not close against the received Brier score"
        )
    sparse = tuple(
        i for i, g in enumerate(groups) if len(g.block_ids) < minimum_group_size
    )
    return MechanismForecastDecomposition(
        assessment,
        forecast,
        minimum_group_size,
        groups,
        frequencies,
        brier,
        reliability,
        resolution,
        uncertainty,
        error,
        sparse,
        "sparse_groups" if sparse else "descriptive_partition",
        attribution=record(
            "decompose_mechanism_forecast_quality",
            (
                BRIER_PARTITION,
                "exact identical-forecast vector reliability/resolution/uncertainty partition",
            ),
        ),
    )
