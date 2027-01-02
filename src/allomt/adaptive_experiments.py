"""Two-stage allostery experiment choice with supplied joint likelihoods."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import fsum, isclose

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import EXPERIMENT_INFORMATION
from .functional_modulation import _finite, _text
from .mechanism_planning import (
    MeasurementInformation,
    MeasurementLikelihood,
    MechanismMeasurement,
    MechanismMeasurementPlan,
    _entropy,
    _evaluate,
)


@dataclass(frozen=True)
class JointMeasurementLikelihood:
    """P(first outcome, second outcome | hypothesis), first index outermost.

    The same pair describes either order. This assumes observing the first
    measurement does not itself alter the second assay's molecular response.
    Destructive or order-dependent interventions need a different model.
    """

    first: str
    second: str
    likelihoods: tuple[MeasurementLikelihood, ...]
    provenance: str

    def __post_init__(self):
        for name in ("first", "second", "provenance"):
            _text(getattr(self, name), name)
        if self.first == self.second:
            raise ValueError("a pair must describe distinct measurements")
        rows = _sequence(self.likelihoods, "joint likelihoods")
        if not rows or any(not isinstance(r, MeasurementLikelihood) for r in rows):
            raise TypeError("supply nonempty MeasurementLikelihood records")
        if len({r.hypothesis_id for r in rows}) != len(rows):
            raise ValueError("joint hypothesis IDs must be unique")
        object.__setattr__(self, "likelihoods", rows)


@dataclass(frozen=True)
class AdaptiveExperimentBranch:
    outcome: str
    probability: float
    selected_second: str | None
    candidates: tuple[MeasurementInformation, ...]


@dataclass(frozen=True)
class AdaptiveExperimentCandidate:
    first: str
    affordable: bool
    information_bits: float
    expected_cost: float
    branches: tuple[AdaptiveExperimentBranch, ...]


@dataclass(frozen=True)
class AdaptiveExperimentPlan(CitedResult):
    plan: MechanismMeasurementPlan
    joint_likelihoods: tuple[JointMeasurementLikelihood, ...]
    assumptions: str
    candidates: tuple[AdaptiveExperimentCandidate, ...]
    selected_first: str | None
    minimum_second_information_bits: float = 0.0


def plan_two_step_mechanism_measurements(
    plan,
    *,
    joint_likelihoods,
    assumptions,
    max_joint_cells=100000,
    minimum_second_information_bits=0.0,
):
    """Optimize expected information after at most two distinct measurements.

    Reuse a one-step plan's question, priors, budget and experiment definitions.
    Require every unordered pair explicitly, with marginals matching that plan;
    never multiply marginal likelihoods to invent independence. Select a second
    experiment separately after each supported first outcome. Every branch fits
    the original budget. The selected second measurement must strictly exceed
    the declared minimum conditional information in bits. The default retains
    the positive-information rule. A zero-information first experiment can be useful in
    combination. Stop when no additional information is available. Pairwise
    tables suffice for this two-step horizon; global joint consistency is not
    certified, and no third measurement or order effect is modeled.
    """
    if not isinstance(plan, MechanismMeasurementPlan):
        raise TypeError("supply a MechanismMeasurementPlan")
    _text(assumptions, "joint model assumptions")
    minimum = _finite(minimum_second_information_bits, "minimum second information")
    if minimum < 0:
        raise ValueError("minimum second information must be nonnegative")
    if type(max_joint_cells) is not int or max_joint_cells < 1:
        raise ValueError("max_joint_cells must be a positive integer")
    supplied = _sequence(joint_likelihoods, "joint measurement models")
    if any(not isinstance(j, JointMeasurementLikelihood) for j in supplied):
        raise TypeError("supply JointMeasurementLikelihood records")
    measurements = {
        c.measurement.measurement_id: c.measurement for c in plan.candidates
    }
    pairs = {frozenset((j.first, j.second)): j for j in supplied}
    expected = {frozenset(pair) for pair in combinations(measurements, 2)}
    if len(pairs) != len(supplied) or pairs.keys() != expected:
        raise ValueError(
            "supply exactly one joint model for every unordered measurement pair"
        )
    cells = sum(len(r.probabilities) for j in supplied for r in j.likelihoods)
    if cells > max_joint_cells:
        raise ValueError("joint likelihood cells exceed the declared work budget")
    ids = tuple(h.hypothesis_id for h in plan.hypotheses)
    tables = {}
    for joint in supplied:
        a, b = measurements[joint.first], measurements[joint.second]
        rows = {r.hypothesis_id: r.probabilities for r in joint.likelihoods}
        if rows.keys() != set(ids) or any(
            len(p) != len(a.outcomes) * len(b.outcomes) for p in rows.values()
        ):
            raise ValueError(
                "joint table must cover all hypotheses and ordered outcome pairs"
            )
        marginals = (
            {r.hypothesis_id: r.probabilities for r in m.likelihoods} for m in (a, b)
        )
        ma, mb = marginals
        for h, values in rows.items():
            matrix = tuple(
                tuple(
                    Fraction(values[i * len(b.outcomes) + j])
                    for j in range(len(b.outcomes))
                )
                for i in range(len(a.outcomes))
            )
            total = sum(sum(row) for row in matrix)
            matrix = tuple(tuple(p / total for p in row) for row in matrix)
            actual_a = tuple(sum(row) for row in matrix)
            actual_b = tuple(
                sum(row[j] for row in matrix) for j in range(len(b.outcomes))
            )
            for actual, declared in ((actual_a, ma[h]), (actual_b, mb[h])):
                if any(
                    bool(x) != bool(y)
                    or not isclose(float(x), y, rel_tol=0, abs_tol=1e-12)
                    for x, y in zip(actual, declared, strict=True)
                ):
                    raise ValueError(
                        "joint marginals must match the one-step likelihoods and support"
                    )
            tables[(a.measurement_id, b.measurement_id, h)] = matrix
            tables[(b.measurement_id, a.measurement_id, h)] = tuple(
                zip(*matrix, strict=True)
            )
    candidates = []
    for first in plan.candidates:
        m = first.measurement
        branches, additional, costs = [], [], []
        remaining = Fraction(str(plan.budget)) - Fraction(str(m.cost))
        for k, outcome in enumerate(first.outcomes):
            conditional = []
            if outcome.posterior is not None and first.affordable:
                for other in measurements.values():
                    if other.measurement_id == m.measurement_id:
                        continue
                    rows = []
                    for h in ids:
                        probabilities = tables[
                            (m.measurement_id, other.measurement_id, h)
                        ][k]
                        mass = sum(probabilities)
                        normalized = (
                            tuple(float(p / mass) for p in probabilities)
                            if mass
                            else (1 / len(probabilities),) * len(probabilities)
                        )
                        if mass and any(
                            p and not q
                            for p, q in zip(probabilities, normalized, strict=True)
                        ):
                            raise ValueError(
                                "positive conditional probability underflows floating-point range"
                            )
                        rows.append(MeasurementLikelihood(h, normalized))
                    conditional_measurement = MechanismMeasurement(
                        other.measurement_id,
                        other.description,
                        other.outcomes,
                        tuple(rows),
                        other.cost,
                        other.cost_unit,
                        "conditional joint model; zero-support hypotheses use irrelevant uniform rows",
                    )
                    conditional.append(
                        _evaluate(
                            conditional_measurement,
                            ids,
                            outcome.posterior,
                            _entropy(outcome.posterior),
                            remaining,
                        )
                    )
            eligible = [
                c for c in conditional if c.affordable and c.information_bits > minimum
            ]
            second = (
                min(
                    eligible,
                    key=lambda c: (
                        -c.information_bits,
                        c.measurement.cost,
                        c.measurement.measurement_id,
                    ),
                )
                if eligible
                else None
            )
            branches.append(
                AdaptiveExperimentBranch(
                    outcome.outcome,
                    outcome.probability,
                    None if second is None else second.measurement.measurement_id,
                    tuple(conditional),
                )
            )
            additional.append(
                outcome.probability * (second.information_bits if second else 0)
            )
            costs.append(
                outcome.probability * (second.measurement.cost if second else 0)
            )
        information = min(
            plan.prior_entropy_bits, first.information_bits + fsum(additional)
        )
        candidates.append(
            AdaptiveExperimentCandidate(
                m.measurement_id,
                first.affordable,
                information,
                m.cost + fsum(costs),
                tuple(branches),
            )
        )
    eligible = [c for c in candidates if c.affordable and c.information_bits > 0]
    selected = (
        min(
            eligible, key=lambda c: (-c.information_bits, c.expected_cost, c.first)
        ).first
        if eligible
        else None
    )
    criteria = (
        (
            (
                EXPERIMENT_INFORMATION,
                "two-stage expected information with supplied dependent outcomes",
            ),
        )
        if candidates
        else ()
    )
    return AdaptiveExperimentPlan(
        plan,
        supplied,
        assumptions,
        tuple(candidates),
        selected,
        minimum,
        attribution=record("plan_two_step_mechanism_measurements", *criteria),
    )
