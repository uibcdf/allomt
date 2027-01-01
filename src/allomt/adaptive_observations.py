"""Receive observed outcomes along an already planned dependent experiment tree."""

from dataclasses import dataclass, replace
from fractions import Fraction

from ._ackredit import CitedResult, record
from .adaptive_experiments import AdaptiveExperimentPlan
from .mechanism_followup import MechanismObservation
from .mechanism_planning import AllostericHypothesis, MechanismMeasurement


@dataclass(frozen=True)
class AdaptiveMechanismUpdate(CitedResult):
    plan: AdaptiveExperimentPlan
    observations: tuple[MechanismObservation, ...]
    first_probability: float
    conditional_second_probability: float | None
    joint_probability: float
    hypotheses: tuple[AllostericHypothesis, ...] | None
    next_measurement: MechanismMeasurement | None
    status: str


def update_two_step_mechanism_hypotheses(
    plan, first_observation, second_observation=None
):
    """Follow the selected first measurement and its selected conditional branch.

    Reuse the plan's computed conditional posteriors; never apply the second
    measurement's original marginal likelihood as an independent observation.
    A first observation can return the next conditional experiment. Observations
    outside model support retain zero probability and no posterior. An unplanned
    measurement, repeated first measurement or mismatched question is invalid.
    No new information-gain method is executed or credited when reading the plan.
    """
    if not isinstance(plan, AdaptiveExperimentPlan):
        raise TypeError("supply an AdaptiveExperimentPlan")
    observations = (
        (first_observation,)
        if second_observation is None
        else (first_observation, second_observation)
    )
    if any(not isinstance(o, MechanismObservation) for o in observations):
        raise TypeError("supply MechanismObservation records")
    if any(o.question != plan.plan.question for o in observations):
        raise ValueError("observations must share the plan's exact molecular question")
    if (
        plan.selected_first is None
        or first_observation.measurement_id != plan.selected_first
    ):
        raise ValueError("first observation must match the selected experiment")
    candidate = next(c for c in plan.candidates if c.first == plan.selected_first)
    base = next(
        c
        for c in plan.plan.candidates
        if c.measurement.measurement_id == plan.selected_first
    )
    outcomes = {o.outcome: o for o in base.outcomes}
    if first_observation.outcome not in outcomes:
        raise ValueError("first observation uses an undeclared outcome")
    first = outcomes[first_observation.outcome]
    branch = next(b for b in candidate.branches if b.outcome == first.outcome)
    posterior, second_probability, next_measurement = first.posterior, None, None
    joint = first.probability
    status = "outside_model_support" if posterior is None else "stopped"
    if branch.selected_second is not None:
        second = next(
            c
            for c in branch.candidates
            if c.measurement.measurement_id == branch.selected_second
        )
        next_measurement = second.measurement
        status = "awaiting_second"
    if second_observation is not None:
        if (
            posterior is None
            or next_measurement is None
            or second_observation.measurement_id != next_measurement.measurement_id
        ):
            raise ValueError(
                "second observation must match a supported selected branch"
            )
        conditional = {o.outcome: o for o in second.outcomes}
        if second_observation.outcome not in conditional:
            raise ValueError("second observation uses an undeclared outcome")
        outcome = conditional[second_observation.outcome]
        second_probability, posterior = outcome.probability, outcome.posterior
        exact_joint = Fraction(first.probability) * Fraction(second_probability)
        joint = float(exact_joint)
        if exact_joint and joint == 0:
            raise ValueError("positive joint observation probability underflows")
        status = "updated" if posterior is not None else "outside_joint_support"
        next_measurement = None
    hypotheses = (
        None
        if posterior is None
        else tuple(
            replace(
                h,
                prior_probability=p,
                provenance=h.provenance
                + "; observed: "
                + "; ".join(o.provenance for o in observations),
            )
            for h, p in zip(plan.plan.hypotheses, posterior, strict=True)
        )
    )
    return AdaptiveMechanismUpdate(
        plan,
        observations,
        first.probability,
        second_probability,
        joint,
        hypotheses,
        next_measurement,
        status,
        attribution=record("update_two_step_mechanism_hypotheses"),
    )
