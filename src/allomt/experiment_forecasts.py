"""Score frozen allostery experiment forecasts against their realized outcomes."""

from dataclasses import dataclass
from math import fsum

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import BRIER
from .functional_modulation import _text
from .mechanism_followup import MechanismObservation
from .mechanism_planning import MechanismMeasurementPlan, _distribution


@dataclass(frozen=True)
class MechanismForecastBlock:
    """One prespecified test unit, with a baseline in the plan's outcome order."""

    block_id: str
    plan: MechanismMeasurementPlan
    observation: MechanismObservation
    baseline: tuple[float, ...]
    provenance: str

    def __post_init__(self):
        _text(self.block_id, "forecast block")
        _text(self.provenance, "frozen forecast and baseline provenance")
        if not isinstance(self.plan, MechanismMeasurementPlan) or not isinstance(
            self.observation, MechanismObservation
        ):
            raise TypeError("supply a mechanism plan and observation")
        object.__setattr__(self, "baseline", _distribution(self.baseline))


@dataclass(frozen=True)
class MechanismForecastAssessment(CitedResult):
    blocks: tuple[MechanismForecastBlock, ...]
    independence: str
    forecast_scores: tuple[float, ...]
    baseline_scores: tuple[float, ...]
    mean_forecast_score: float
    mean_baseline_score: float
    mean_gain: float
    outside_model_support: tuple[str, ...]


def assess_mechanism_forecasts(blocks, *, independence):
    """Original multiclass Brier sum score (0..2), equally weighted by block.

    Positive gain means lower squared probability error than the frozen
    baseline on the same outcomes. This assesses predictive quality, not
    calibration alone or the truth of a latent mechanism. No uncertainty is
    inferred from reused controls or sequentially dependent observations.
    A modeled zero-probability outcome remains scoreable and is explicitly
    flagged; an undeclared outcome or mismatched molecular question is invalid.
    """
    blocks = _sequence(blocks, "forecast blocks")
    if not blocks or any(not isinstance(b, MechanismForecastBlock) for b in blocks):
        raise TypeError("supply nonempty MechanismForecastBlock records")
    if len({b.block_id for b in blocks}) != len(blocks):
        raise ValueError("forecast block IDs must be unique")
    _text(independence, "test block independence declaration")
    scores, baselines, outside, signature = [], [], [], None
    for block in blocks:
        plan, observed = block.plan, block.observation
        if observed.question != plan.question:
            raise ValueError(
                "forecast and observation must share the molecular question"
            )
        matching = [
            c
            for c in plan.candidates
            if c.measurement.measurement_id == observed.measurement_id
        ]
        if len(matching) != 1:
            raise ValueError(
                "the observed measurement must occur exactly once in the plan"
            )
        candidate = matching[0]
        measurement = candidate.measurement
        current = (
            plan.question,
            measurement.measurement_id,
            measurement.description,
            measurement.outcomes,
        )
        if signature is not None and signature != current:
            raise ValueError(
                "blocks must share question and experimental outcome semantics"
            )
        signature = current
        if observed.outcome not in measurement.outcomes or len(block.baseline) != len(
            measurement.outcomes
        ):
            raise ValueError(
                "observation and baseline must use the declared outcome panel"
            )
        realized = measurement.outcomes.index(observed.outcome)
        predicted = tuple(o.probability for o in candidate.outcomes)
        scores.append(fsum((p - (i == realized)) ** 2 for i, p in enumerate(predicted)))
        baselines.append(
            fsum((p - (i == realized)) ** 2 for i, p in enumerate(block.baseline))
        )
        if predicted[realized] == 0:
            outside.append(block.block_id)
    n = len(blocks)
    forecast, baseline = fsum(s / n for s in scores), fsum(s / n for s in baselines)
    return MechanismForecastAssessment(
        blocks,
        independence,
        tuple(scores),
        tuple(baselines),
        forecast,
        baseline,
        baseline - forecast,
        tuple(outside),
        attribution=record(
            "assess_mechanism_forecasts",
            (
                BRIER,
                "original multiclass squared probability score on held-out experiment outcomes",
            ),
        ),
    )
