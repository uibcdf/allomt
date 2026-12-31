"""Select a next measurement that distinguishes declared allostery hypotheses."""

from dataclasses import dataclass
from fractions import Fraction
from math import fsum, isclose, log2

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import EXPERIMENT_INFORMATION
from .functional_modulation import _finite, _text
from .measurement_planning import _cost


def _probability(value):
    value = _finite(value, "probability")
    if not 0 <= value <= 1:
        raise ValueError("probabilities must lie in [0, 1]")
    return value


def _distribution(values):
    values = tuple(_probability(value) for value in _sequence(values, "probabilities"))
    total = fsum(values)
    if not values or not isclose(total, 1.0, rel_tol=0, abs_tol=1e-12):
        raise ValueError("a probability distribution must sum to one")
    # Correct only accepted summation rounding, never missing outcome mass.
    return tuple(value / total for value in values)


def _entropy(probabilities):
    return -fsum(p * log2(p) for p in probabilities if p)


@dataclass(frozen=True)
class AllostericMechanismQuestion:
    """The shared molecular question to which all candidate measurements refer."""

    target: str
    construct: str
    intervention: str
    receiver: str
    conditions: str

    def __post_init__(self):
        for name in self.__dataclass_fields__:
            _text(getattr(self, name), name)


@dataclass(frozen=True)
class AllostericHypothesis:
    """A specified mechanism and an explicit prior probability, not a fitted model."""

    hypothesis_id: str
    description: str
    prior_probability: float
    provenance: str

    def __post_init__(self):
        for name in ("hypothesis_id", "description", "provenance"):
            _text(getattr(self, name), name)
        object.__setattr__(
            self, "prior_probability", _probability(self.prior_probability)
        )


@dataclass(frozen=True)
class MeasurementLikelihood:
    """Outcome probabilities conditional on one hypothesis in declared order."""

    hypothesis_id: str
    probabilities: tuple[float, ...]

    def __post_init__(self):
        _text(self.hypothesis_id, "hypothesis ID")
        object.__setattr__(self, "probabilities", _distribution(self.probabilities))


@dataclass(frozen=True)
class MechanismMeasurement:
    """One indivisible proposed experiment, including unsuccessful outcomes.

    Outcome labels and their interpretation are supplied before observing the
    experiment. Likelihoods must include every declared hypothesis. Cost is a
    nonnegative amount in the caller's common accounting unit, without exchange
    rates or physical-unit conversion. No independent-repeat assumption is made.
    """

    measurement_id: str
    description: str
    outcomes: tuple[str, ...]
    likelihoods: tuple[MeasurementLikelihood, ...]
    cost: float
    cost_unit: str
    provenance: str

    def __post_init__(self):
        for name in ("measurement_id", "description", "cost_unit", "provenance"):
            _text(getattr(self, name), name)
        outcomes = _sequence(self.outcomes, "measurement outcomes")
        for outcome in outcomes:
            _text(outcome, "outcome label")
        if not outcomes or len(set(outcomes)) != len(outcomes):
            raise ValueError("measurement outcome labels must be nonempty and unique")
        rows = _sequence(self.likelihoods, "likelihood rows")
        if not rows or any(not isinstance(row, MeasurementLikelihood) for row in rows):
            raise TypeError("supply MeasurementLikelihood rows")
        if len({row.hypothesis_id for row in rows}) != len(rows):
            raise ValueError("duplicate hypothesis in measurement likelihoods")
        if any(len(row.probabilities) != len(outcomes) for row in rows):
            raise ValueError("likelihood columns must match all declared outcomes")
        object.__setattr__(self, "outcomes", outcomes)
        object.__setattr__(self, "likelihoods", rows)
        object.__setattr__(self, "cost", _cost(self.cost, "measurement cost"))


@dataclass(frozen=True)
class MechanismOutcome:
    """Predictive probability and posterior in the plan's hypothesis order.

    A zero-probability outcome has no posterior. It indicates an outcome outside
    the declared model if later observed; it must not become a confident answer.
    """

    outcome: str
    probability: float
    posterior: tuple[float, ...] | None


@dataclass(frozen=True)
class MeasurementInformation:
    """Expected information under the supplied prior and observation model."""

    measurement: MechanismMeasurement
    information_bits: float
    expected_entropy_bits: float
    affordable: bool
    outcomes: tuple[MechanismOutcome, ...]


@dataclass(frozen=True)
class MechanismMeasurementPlan(CitedResult):
    """One next experiment, with all considered alternatives and assumptions."""

    question: AllostericMechanismQuestion
    hypotheses: tuple[AllostericHypothesis, ...]
    prior: tuple[float, ...]
    prior_entropy_bits: float
    budget: float
    cost_unit: str
    candidates: tuple[MeasurementInformation, ...]
    selected_measurement_id: str | None


def _evaluate(measurement, ids, prior, entropy, budget):
    likelihoods = {
        row.hypothesis_id: row.probabilities for row in measurement.likelihoods
    }
    if likelihoods.keys() != set(ids):
        raise ValueError("each measurement must supply exactly the declared hypotheses")
    predictions, terms = [], []
    for index, outcome in enumerate(measurement.outcomes):
        probabilities = tuple(likelihoods[key][index] for key in ids)
        exact_joint = tuple(
            Fraction(p) * Fraction(likelihood)
            for p, likelihood in zip(prior, probabilities, strict=True)
        )
        exact_predictive = sum(exact_joint)
        predictive = float(exact_predictive)
        if exact_predictive and not predictive:
            raise ValueError(
                "positive predictive probability underflows floating-point range"
            )
        joint = tuple(map(float, exact_joint))
        posterior = (
            tuple(float(p / exact_predictive) for p in exact_joint)
            if exact_predictive
            else None
        )
        if posterior is not None and any(
            mass and not p for mass, p in zip(exact_joint, posterior, strict=True)
        ):
            raise ValueError(
                "positive posterior probability underflows floating-point range"
            )
        predictions.append(MechanismOutcome(outcome, predictive, posterior))
        if predictive:
            terms.extend(
                mass * (log2(likelihood) - log2(predictive))
                for mass, likelihood in zip(joint, probabilities, strict=True)
                if mass
            )
    supported_rows = {likelihoods[key] for key, p in zip(ids, prior, strict=True) if p}
    # Exactly identical experiments cannot distinguish supported hypotheses.
    # Avoid selecting them solely because multiplication rounded their mixture.
    information = (
        0.0 if len(supported_rows) == 1 else min(entropy, max(0.0, fsum(terms)))
    )
    return MeasurementInformation(
        measurement,
        information,
        entropy - information,
        Fraction(str(measurement.cost)) <= budget,
        tuple(predictions),
    )


def plan_mechanism_measurement(
    question: AllostericMechanismQuestion,
    *,
    hypotheses,
    measurements,
    budget: float,
    cost_unit: str,
) -> MechanismMeasurementPlan:
    """Choose the affordable next measurement with highest expected information.

    Use Lindley's expected reduction of uncertainty, in bits, for a finite set
    of caller-declared allosteric hypotheses. Break exact ties by lower cost
    then measurement ID; retain every candidate and its conditional outcomes.
    Select nothing when no affordable measurement has positive information.

    This is a one-step decision, not a portfolio optimizer or a general kinetic
    inference engine. It does not multiply repeat likelihoods, infer priors,
    establish equilibrium or claim that the hypotheses exhaust real mechanisms.
    The existing coverage planner remains available for a different objective.
    """
    if not isinstance(question, AllostericMechanismQuestion):
        raise TypeError("supply an AllostericMechanismQuestion")
    _text(cost_unit, "budget cost unit")
    budget = _cost(budget, "budget")
    hypotheses = _sequence(hypotheses, "hypotheses")
    if not hypotheses or any(
        not isinstance(row, AllostericHypothesis) for row in hypotheses
    ):
        raise TypeError("supply AllostericHypothesis records")
    ids = tuple(row.hypothesis_id for row in hypotheses)
    if len(set(ids)) != len(ids):
        raise ValueError("hypothesis IDs must be unique")
    prior = _distribution(tuple(row.prior_probability for row in hypotheses))
    entropy = _entropy(prior)
    measurements = _sequence(measurements, "candidate measurements")
    if any(not isinstance(row, MechanismMeasurement) for row in measurements):
        raise TypeError("supply MechanismMeasurement records")
    if len({row.measurement_id for row in measurements}) != len(measurements):
        raise ValueError("measurement IDs must be unique")
    if any(row.cost_unit != cost_unit for row in measurements):
        raise ValueError("each measurement must use the budget's cost unit")
    evaluated = tuple(
        _evaluate(row, ids, prior, entropy, Fraction(str(budget)))
        for row in measurements
    )
    eligible = [row for row in evaluated if row.affordable and row.information_bits > 0]
    selected = (
        min(
            eligible,
            key=lambda row: (
                -row.information_bits,
                row.measurement.cost,
                row.measurement.measurement_id,
            ),
        ).measurement.measurement_id
        if eligible
        else None
    )
    return MechanismMeasurementPlan(
        question,
        hypotheses,
        prior,
        entropy,
        budget,
        cost_unit,
        evaluated,
        selected,
        attribution=record(
            "plan_mechanism_measurement",
            (
                EXPERIMENT_INFORMATION,
                "expected information gain between allostery hypotheses",
            ),
        ),
    )
