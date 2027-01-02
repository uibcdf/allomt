"""Calibrate experiment likelihoods from complete hypothesis-labelled blocks."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations, product
from math import fsum

from ._private.validation import _sequence
from .adaptive_experiments import JointMeasurementLikelihood
from .categorical_forecasts import (
    CategoricalObservation,
    CategoricalOutcomeForecast,
    calibrate_categorical_outcomes,
)
from .functional_modulation import _finite, _text
from .measurement_planning import _cost
from .mechanism_planning import (
    MeasurementLikelihood,
    MechanismMeasurement,
    _distribution,
)


@dataclass(frozen=True)
class CategoricalMeasurementDesign:
    measurement_id: str
    description: str
    outcomes: tuple[str, ...]
    cost: float

    def __post_init__(self):
        _text(self.measurement_id, "measurement ID")
        _text(self.description, "measurement description")
        outcomes = _sequence(self.outcomes, "outcome labels")
        for value in outcomes:
            _text(value, "outcome label")
        if len(outcomes) < 2 or len(set(outcomes)) != len(outcomes):
            raise ValueError("each measurement needs at least two distinct outcomes")
        object.__setattr__(self, "outcomes", outcomes)
        object.__setattr__(self, "cost", _cost(self.cost, "measurement cost"))


@dataclass(frozen=True)
class JointCalibrationBlock:
    """One complete axis of observations with a separately established label."""

    block_id: str
    hypothesis_id: str
    outcomes: tuple[str, ...]
    provenance: str

    def __post_init__(self):
        for name in ("block_id", "hypothesis_id", "provenance"):
            _text(getattr(self, name), name)
        outcomes = _sequence(self.outcomes, "paired outcomes")
        for value in outcomes:
            _text(value, "paired outcome label")
        object.__setattr__(self, "outcomes", outcomes)


@dataclass(frozen=True)
class CalibratedMeasurementPair:
    likelihood: JointMeasurementLikelihood
    outcome_pairs: tuple[tuple[str, str], ...]
    forecasts: tuple[CategoricalOutcomeForecast, ...]
    independent_baselines: tuple[MeasurementLikelihood, ...]


@dataclass(frozen=True)
class JointOutcomeCalibration:
    designs: tuple[CategoricalMeasurementDesign, ...]
    hypotheses: tuple[str, ...]
    blocks: tuple[JointCalibrationBlock, ...]
    measurements: tuple[MechanismMeasurement, ...]
    pairs: tuple[CalibratedMeasurementPair, ...]
    total_pseudocount: float
    assumptions: str


def calibrate_joint_measurements(
    *,
    designs,
    hypotheses,
    blocks,
    cost_unit,
    total_pseudocount,
    assumptions,
    max_pair_cells=100000,
):
    """Fit every pair on the same complete blocks with a shared prior mass.

    Joint outcomes are encoded as zero-based first-major positions for the
    reusable categorical scorer. A uniform total prior mass gives each
    measurement the same prior marginal across all of its pairs, even when
    partner measurements have different cardinalities. No joint distribution
    over three or more experiments is inferred. IDs can recur across known
    classes on a shared date, but may appear only once within each class.
    """
    designs = _sequence(designs, "measurement designs")
    hypotheses = _sequence(hypotheses, "labelled hypotheses")
    blocks = _sequence(blocks, "calibration blocks")
    if len(designs) < 2 or any(
        not isinstance(d, CategoricalMeasurementDesign) for d in designs
    ):
        raise ValueError("supply at least two CategoricalMeasurementDesign records")
    if len({d.measurement_id for d in designs}) != len(designs):
        raise ValueError("measurement IDs must be unique")
    for label in hypotheses:
        _text(label, "hypothesis label")
    if not hypotheses or len(set(hypotheses)) != len(hypotheses):
        raise ValueError("hypothesis labels must be nonempty and unique")
    _text(cost_unit, "measurement cost unit")
    _text(assumptions, "paired calibration assumptions")
    prior = _finite(total_pseudocount, "total pseudocount")
    if prior < 0:
        raise ValueError("total pseudocount must be nonnegative")
    if type(max_pair_cells) is not int or max_pair_cells < 1:
        raise ValueError("max_pair_cells must be a positive integer")
    widths = tuple(len(d.outcomes) for d in designs)
    if (
        len(hypotheses) * sum(a * b for a, b in combinations(widths, 2))
        > max_pair_cells
    ):
        raise ValueError("joint calibration pair matrix exceeds the work budget")
    observations = defaultdict(list)
    seen = set()
    for block in blocks:
        if not isinstance(block, JointCalibrationBlock):
            raise TypeError("supply JointCalibrationBlock records")
        if (
            block.hypothesis_id not in hypotheses
            or len(block.outcomes) != len(designs)
            or any(
                value not in d.outcomes
                for d, value in zip(designs, block.outcomes, strict=True)
            )
        ):
            raise ValueError(
                "each block must cover the declared measurement and hypothesis axes"
            )
        key = (block.hypothesis_id, block.block_id)
        if key in seen:
            raise ValueError("block IDs must be unique within each labelled hypothesis")
        seen.add(key)
        observations[block.hypothesis_id].append(block)
    if any(label not in observations for label in hypotheses):
        raise ValueError(
            "every hypothesis needs at least one observed calibration block"
        )
    pairs, marginal_rows = [], {}
    for i, j in combinations(range(len(designs)), 2):
        first, second = designs[i], designs[j]
        joint_outcomes = tuple(product(first.outcomes, second.outcomes))
        indexes = {pair: str(k) for k, pair in enumerate(joint_outcomes)}
        pseudocount = prior / len(joint_outcomes)
        if prior and not pseudocount:
            raise ValueError("positive joint pseudocount underflows")
        fitted, joint_rows, independent_rows = [], [], []
        for label in hypotheses:
            preview = calibrate_categorical_outcomes(
                endpoint=f"{label}: {first.measurement_id} × {second.measurement_id}",
                outcomes=tuple(indexes.values()),
                calibration=tuple(
                    CategoricalObservation(
                        b.block_id, indexes[b.outcomes[i], b.outcomes[j]], b.provenance
                    )
                    for b in observations[label]
                ),
                pseudocount=pseudocount,
                exchangeability=assumptions,
            )
            fitted.append(preview)
            values = preview.probabilities
            width = len(second.outcomes)
            left = _distribution(
                tuple(fsum(values[k : k + width]) for k in range(0, len(values), width))
            )
            right = _distribution(tuple(fsum(values[k::width]) for k in range(width)))
            for index, marginal in ((i, left), (j, right)):
                marginal_rows.setdefault(
                    (index, label), MeasurementLikelihood(label, marginal)
                )
            independent = tuple(a * b for a in left for b in right)
            if any(
                a and b and not value
                for (a, b), value in zip(product(left, right), independent, strict=True)
            ):
                raise ValueError("positive independent baseline probability underflows")
            independent_rows.append(MeasurementLikelihood(label, independent))
            joint_rows.append(MeasurementLikelihood(label, values))
        likelihood = JointMeasurementLikelihood(
            first.measurement_id, second.measurement_id, tuple(joint_rows), assumptions
        )
        pairs.append(
            CalibratedMeasurementPair(
                likelihood, joint_outcomes, tuple(fitted), tuple(independent_rows)
            )
        )
    measurements = tuple(
        MechanismMeasurement(
            d.measurement_id,
            d.description,
            d.outcomes,
            tuple(marginal_rows[i, label] for label in hypotheses),
            d.cost,
            cost_unit,
            assumptions,
        )
        for i, d in enumerate(designs)
    )
    return JointOutcomeCalibration(
        designs, hypotheses, blocks, measurements, tuple(pairs), prior, assumptions
    )


def blend_joint_measurement_likelihoods(calibration, *, dependence_weight):
    """Mix fitted joint tables with products of the same fitted marginals.

    Weight zero selects independence and weight one selects the fitted joint
    model. Intermediate weights retain the same single-readout probabilities.
    This is a declared sensitivity scenario. It estimates no mixture weight
    and introduces no information about combinations of three readouts.
    """
    if not isinstance(calibration, JointOutcomeCalibration):
        raise TypeError("supply a JointOutcomeCalibration")
    weight = _finite(dependence_weight, "dependence weight")
    if not 0 <= weight <= 1:
        raise ValueError("dependence weight must lie between zero and one")
    tables = []
    for pair in calibration.pairs:
        observed = pair.likelihood
        if weight == 1:
            tables.append(observed)
            continue
        rows = pair.independent_baselines
        if weight:
            blended = []
            for original, independent in zip(observed.likelihoods, rows, strict=True):
                cells = tuple(
                    zip(original.probabilities, independent.probabilities, strict=True)
                )
                values = tuple(weight * p + (1 - weight) * q for p, q in cells)
                if any(
                    (p or q) and value == 0
                    for (p, q), value in zip(cells, values, strict=True)
                ):
                    raise ValueError("positive blended cell probability underflows")
                blended.append(MeasurementLikelihood(original.hypothesis_id, values))
            rows = tuple(blended)
        tables.append(
            JointMeasurementLikelihood(
                observed.first,
                observed.second,
                rows,
                f"{observed.provenance}; joint weight {weight:g}, complement on product marginals",
            )
        )
    return tuple(tables)
