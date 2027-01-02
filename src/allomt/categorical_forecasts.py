"""Empirical outcome forecasts and verification on declared experiment blocks."""

from collections import Counter
from dataclasses import dataclass
from math import fsum, log2

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import BRIER, CATEGORICAL_PREDICTIVE, LOGARITHMIC_SCORE
from .functional_modulation import _finite, _text
from .mechanism_planning import _distribution


@dataclass(frozen=True)
class CategoricalObservation:
    block_id: str
    outcome: str
    provenance: str

    def __post_init__(self):
        _text(self.block_id, "experimental block")
        _text(self.outcome, "observed category")
        _text(self.provenance, "observation provenance")


def _observations(rows, outcomes):
    rows = _sequence(rows, "observation blocks")
    if not rows or any(not isinstance(row, CategoricalObservation) for row in rows):
        raise TypeError("supply nonempty CategoricalObservation blocks")
    ids = {row.block_id for row in rows}
    if len(ids) != len(rows):
        raise ValueError("experimental block IDs must be unique")
    if any(row.outcome not in outcomes for row in rows):
        raise ValueError("observations must use the declared outcomes")
    return rows, ids


@dataclass(frozen=True)
class CategoricalOutcomeForecast(CitedResult):
    endpoint: str
    outcomes: tuple[str, ...]
    calibration: tuple[CategoricalObservation, ...]
    exchangeability: str
    pseudocount: float
    counts: tuple[int, ...]
    probabilities: tuple[float, ...]


def calibrate_categorical_outcomes(
    *, endpoint, outcomes, calibration, pseudocount, exchangeability
):
    """Estimate one outcome vector with equal independent-block weights.

    With positive symmetric pseudocount a, use the Dirichlet predictive
    probability (n_i + a)/(n + k*a). At a=0 use empirical frequencies.
    Specify a and category semantics before scoring reserved observations.
    Exchangeability is a caller assumption about the assay and its blocks.
    """
    _text(endpoint, "categorical endpoint")
    _text(exchangeability, "block exchangeability declaration")
    outcomes = _sequence(outcomes, "outcomes")
    for label in outcomes:
        _text(label, "outcome label")
    if len(outcomes) < 2 or len(set(outcomes)) != len(outcomes):
        raise ValueError("supply at least two unique outcome labels")
    rows, _ = _observations(calibration, outcomes)
    a = _finite(pseudocount, "pseudocount")
    if a < 0:
        raise ValueError("pseudocount must be nonnegative")
    received = Counter(row.outcome for row in rows)
    counts = tuple(received[label] for label in outcomes)
    scale = max(1.0, a)
    total = len(rows) / scale + len(outcomes) * (a / scale)
    probabilities = _distribution(
        tuple((n / scale + a / scale) / total for n in counts)
    )
    if a and any(p == 0 for p in probabilities):
        raise ValueError("positive predictive probability underflows")
    criteria = (
        (
            (
                CATEGORICAL_PREDICTIVE,
                "symmetric additive categorical predictive probabilities",
            ),
        )
        if a
        else ()
    )
    return CategoricalOutcomeForecast(
        endpoint,
        outcomes,
        rows,
        exchangeability,
        a,
        counts,
        probabilities,
        attribution=record("calibrate_categorical_outcomes", *criteria),
    )


@dataclass(frozen=True)
class CategoricalForecastLoss:
    block: CategoricalObservation
    forecast_brier: float
    baseline_brier: float
    forecast_log_bits: float | None
    baseline_log_bits: float | None


@dataclass(frozen=True)
class CategoricalForecastAssessment(CitedResult):
    forecast: CategoricalOutcomeForecast
    baseline: tuple[float, ...]
    baseline_context: str
    transfer_assumptions: str
    rows: tuple[CategoricalForecastLoss, ...]
    mean_forecast_brier: float
    mean_baseline_brier: float
    mean_forecast_log_bits: float | None
    mean_baseline_log_bits: float | None
    forecast_zero_support: tuple[str, ...]
    baseline_zero_support: tuple[str, ...]
    log_comparison: str


def _loss(probabilities, index):
    brier = fsum((p - (i == index)) ** 2 for i, p in enumerate(probabilities))
    probability = probabilities[index]
    return brier, -log2(probability) if probability else None


def assess_categorical_forecasts(
    forecast, *, observations, baseline, baseline_context, transfer_assumptions
):
    """Score a calibrated vector and fixed baseline on disjoint held-out blocks.

    Block IDs refer to the original experimental units. Keep dependence
    across assessments in the study design. A realized probability of zero
    implies infinite log loss, represented by None plus explicit block IDs.
    Multiclass Brier uses the sum convention. No clipping or data-driven
    adjustment of the baseline is applied.
    """
    if not isinstance(forecast, CategoricalOutcomeForecast):
        raise TypeError("supply a CategoricalOutcomeForecast")
    _text(baseline_context, "baseline declaration")
    _text(transfer_assumptions, "transfer assumptions")
    baseline = _distribution(baseline)
    if len(baseline) != len(forecast.outcomes):
        raise ValueError("baseline must match the forecast outcome axis")
    observations, ids = _observations(observations, forecast.outcomes)
    if ids.intersection(row.block_id for row in forecast.calibration):
        raise ValueError("calibration and evaluation blocks must be disjoint")
    losses = []
    for observation in observations:
        index = forecast.outcomes.index(observation.outcome)
        brier, log = _loss(forecast.probabilities, index)
        base_brier, base_log = _loss(baseline, index)
        losses.append(
            CategoricalForecastLoss(observation, brier, base_brier, log, base_log)
        )
    n = len(losses)
    zeros = tuple(row.block.block_id for row in losses if row.forecast_log_bits is None)
    base_zeros = tuple(
        row.block.block_id for row in losses if row.baseline_log_bits is None
    )
    brier = fsum(row.forecast_brier / n for row in losses)
    base_brier = fsum(row.baseline_brier / n for row in losses)
    log = None if zeros else fsum(row.forecast_log_bits / n for row in losses)
    base_log = None if base_zeros else fsum(row.baseline_log_bits / n for row in losses)
    if zeros and base_zeros:
        comparison = "both_infinite"
    elif zeros or (not base_zeros and log > base_log):
        comparison = "baseline_lower"
    elif base_zeros or log < base_log:
        comparison = "forecast_lower"
    else:
        comparison = "equal"
    return CategoricalForecastAssessment(
        forecast,
        baseline,
        baseline_context,
        transfer_assumptions,
        tuple(losses),
        brier,
        base_brier,
        log,
        base_log,
        zeros,
        base_zeros,
        comparison,
        attribution=record(
            "assess_categorical_forecasts",
            (BRIER, "multiclass Brier sum on reserved observed outcomes"),
            (LOGARITHMIC_SCORE, "logarithmic loss in bits with exact zero support"),
        ),
    )


@dataclass(frozen=True)
class CategoricalOutcomeCoverage:
    outcome: str
    calibration_blocks: int
    evaluated_blocks: int
    mean_forecast_brier: float | None
    mean_baseline_brier: float | None
    mean_forecast_log_bits: float | None
    mean_baseline_log_bits: float | None
    forecast_zero_support: tuple[str, ...]
    baseline_zero_support: tuple[str, ...]


def summarize_categorical_outcome_coverage(assessment):
    """Resolve score and calibration coverage for each declared observed category.

    The input already carries scoring credit. Conditional category means
    diagnose where scores came from. An empty category carries no mean,
    while explicit zero-support blocks mark infinite category log loss.
    """
    if not isinstance(assessment, CategoricalForecastAssessment):
        raise TypeError("supply a CategoricalForecastAssessment")
    rows = []
    for outcome, count in zip(
        assessment.forecast.outcomes, assessment.forecast.counts, strict=True
    ):
        selected = tuple(row for row in assessment.rows if row.block.outcome == outcome)
        forecast_zeros = tuple(
            row.block.block_id for row in selected if row.forecast_log_bits is None
        )
        baseline_zeros = tuple(
            row.block.block_id for row in selected if row.baseline_log_bits is None
        )
        n = len(selected)
        rows.append(
            CategoricalOutcomeCoverage(
                outcome,
                count,
                n,
                fsum(row.forecast_brier / n for row in selected) if n else None,
                fsum(row.baseline_brier / n for row in selected) if n else None,
                fsum(row.forecast_log_bits / n for row in selected)
                if n and not forecast_zeros
                else None,
                fsum(row.baseline_log_bits / n for row in selected)
                if n and not baseline_zeros
                else None,
                forecast_zeros,
                baseline_zeros,
            )
        )
    return tuple(rows)
