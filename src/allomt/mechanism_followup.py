"""Observed updates and finite scenario sensitivity for allostery experiments."""

from dataclasses import dataclass, replace

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import MINIMAX_REGRET
from .functional_modulation import _text
from .mechanism_planning import (
    AllostericHypothesis,
    AllostericMechanismQuestion,
    MechanismMeasurementPlan,
)


@dataclass(frozen=True)
class MechanismObservation:
    """One observed categorical result in the plan's exact molecular context."""

    question: AllostericMechanismQuestion
    measurement_id: str
    outcome: str
    provenance: str

    def __post_init__(self):
        if not isinstance(self.question, AllostericMechanismQuestion):
            raise TypeError("supply an AllostericMechanismQuestion")
        for name in ("measurement_id", "outcome", "provenance"):
            _text(getattr(self, name), name)


@dataclass(frozen=True)
class MechanismUpdate(CitedResult):
    """An observed posterior, or an explicit failure of declared model support."""

    plan: MechanismMeasurementPlan
    observation: MechanismObservation
    status: str
    predictive_probability: float
    hypotheses: tuple[AllostericHypothesis, ...] | None


def update_mechanism_hypotheses(plan, observation) -> MechanismUpdate:
    """Condition a previously declared plan on exactly one observed outcome.

    Reuse its calculated posterior; do not multiply correlated observations or
    revive hypotheses assigned zero prior mass. A zero-probability observation
    returns ``outside_model_support`` and no posterior. Updated hypotheses can
    enter a new plan, whose likelihoods must be conditional on existing evidence.
    No new information-gain calculation or literature credit is executed here.
    """
    if not isinstance(plan, MechanismMeasurementPlan):
        raise TypeError("supply a MechanismMeasurementPlan")
    if not isinstance(observation, MechanismObservation):
        raise TypeError("supply a MechanismObservation")
    if observation.question != plan.question:
        raise ValueError("observation and plan must share the exact molecular question")
    candidates = {row.measurement.measurement_id: row for row in plan.candidates}
    if observation.measurement_id not in candidates:
        raise ValueError("observation must identify a declared measurement")
    outcomes = {
        row.outcome: row for row in candidates[observation.measurement_id].outcomes
    }
    if observation.outcome not in outcomes:
        raise ValueError("observation must identify a declared outcome")
    outcome = outcomes[observation.outcome]
    hypotheses = (
        None
        if outcome.posterior is None
        else tuple(
            replace(
                row,
                prior_probability=p,
                provenance=f"{row.provenance}; observation: {observation.provenance}",
            )
            for row, p in zip(plan.hypotheses, outcome.posterior, strict=True)
        )
    )
    return MechanismUpdate(
        plan,
        observation,
        "outside_model_support" if hypotheses is None else "updated",
        outcome.probability,
        hypotheses,
    )


@dataclass(frozen=True)
class MechanismPlanningScenario:
    """A declared prior/likelihood scenario, without an invented scenario weight."""

    scenario_id: str
    plan: MechanismMeasurementPlan
    provenance: str

    def __post_init__(self):
        _text(self.scenario_id, "scenario ID")
        _text(self.provenance, "scenario provenance")
        if not isinstance(self.plan, MechanismMeasurementPlan):
            raise TypeError("supply a MechanismMeasurementPlan")


@dataclass(frozen=True)
class MeasurementRobustness:
    """Information and regret in bits over the supplied finite scenarios."""

    measurement_id: str
    information_range_bits: tuple[float, float]
    worst_regret_bits: float | None
    selected_in: tuple[str, ...]
    affordable: bool


@dataclass(frozen=True)
class MechanismPlanningRobustness(CitedResult):
    """Sensitivity of one-step choices, without a probabilistic confidence claim."""

    scenarios: tuple[MechanismPlanningScenario, ...]
    candidates: tuple[MeasurementRobustness, ...]
    stable_choice: bool
    selected_measurement_id: str | None


def _signature(plan):
    return (
        plan.question,
        tuple(sorted((row.hypothesis_id, row.description) for row in plan.hypotheses)),
        plan.budget,
        plan.cost_unit,
        tuple(
            sorted(
                (
                    row.measurement.measurement_id,
                    row.measurement.description,
                    row.measurement.outcomes,
                    row.measurement.cost,
                    row.measurement.cost_unit,
                )
                for row in plan.candidates
            )
        ),
    )


def assess_mechanism_planning_robustness(scenarios) -> MechanismPlanningRobustness:
    """Compare matched plans and choose the affordable minimum worst regret.

    Regret is each scenario's best affordable information minus the candidate's
    information; it is unavailable for unaffordable candidates. Break exact
    ties by cost then ID. Select nothing when every
    affordable candidate is uninformative in every scenario. Ranges describe
    only supplied scenarios; they are not confidence intervals. The aggregation
    follows Savage's minimax-regret decision criterion on information utilities.
    Information itself is reused from the input plans, without recalculation.
    """
    scenarios = _sequence(scenarios, "planning scenarios")
    if not scenarios or any(
        not isinstance(row, MechanismPlanningScenario) for row in scenarios
    ):
        raise TypeError("supply nonempty MechanismPlanningScenario records")
    if len({row.scenario_id for row in scenarios}) != len(scenarios):
        raise ValueError("scenario IDs must be unique")
    first = scenarios[0].plan
    if any(_signature(row.plan) != _signature(first) for row in scenarios[1:]):
        raise ValueError(
            "scenarios must share hypotheses, experiments, context and budget"
        )
    maps = [
        {row.measurement.measurement_id: row for row in s.plan.candidates}
        for s in scenarios
    ]
    best = [
        max((r.information_bits for r in m.values() if r.affordable), default=0)
        for m in maps
    ]
    rows = []
    costs = {}
    for candidate in first.candidates:
        key = candidate.measurement.measurement_id
        values = [m[key].information_bits for m in maps]
        costs[key] = candidate.measurement.cost
        rows.append(
            MeasurementRobustness(
                key,
                (min(values), max(values)),
                max(
                    max(0.0, top - value)
                    for top, value in zip(best, values, strict=True)
                )
                if candidate.affordable
                else None,
                tuple(
                    s.scenario_id
                    for s in scenarios
                    if s.plan.selected_measurement_id == key
                ),
                candidate.affordable,
            )
        )
    eligible = [
        row for row in rows if row.affordable and row.information_range_bits[1] > 0
    ]
    selected = (
        min(
            eligible,
            key=lambda r: (
                r.worst_regret_bits,
                costs[r.measurement_id],
                r.measurement_id,
            ),
        )
        if eligible
        else None
    )
    return MechanismPlanningRobustness(
        scenarios,
        tuple(rows),
        len({s.plan.selected_measurement_id for s in scenarios}) == 1,
        selected.measurement_id if selected else None,
        attribution=record(
            "assess_mechanism_planning_robustness",
            *((MINIMAX_REGRET, "finite-scenario minimax regret for experiment choice"),)
            if any(row.affordable for row in rows)
            else (),
        ),
    )
