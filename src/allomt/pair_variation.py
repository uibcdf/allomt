"""Compare residue-pair motion and community maps across conditions and samples."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from statistics import fmean
from typing import Literal

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import MEAN_SPLIT_DISTANCE, SPLIT_DISTANCE
from .functional_modulation import _finite, _text
from .site_assessment import ReceptorContext, _atoms

_Pair = tuple[int, int]
_Observable = Literal["signed", "magnitude", "coassignment"]


@dataclass(frozen=True)
class PairMapSample:
    """One aggregate over named runs, keyed by unordered reference atom pairs.

    Supply signed correlations for both continuous observables. For
    coassignment, use booleans denoting membership of the same selected
    community. Only score pairs with known support on all four maps.
    """

    runs: Sequence[str]
    values: Mapping[_Pair, float | bool]


@dataclass(frozen=True)
class PairVariation(CitedResult):
    """Mean squared differences and disjoint contrast products per atom pair.

    The four stored samples keep the input signs, including for magnitude.
    A negative excess is possible. It is not a negative physical distance.
    """

    reference: ReceptorContext
    observable: _Observable
    provenance: str
    before: tuple[PairMapSample, PairMapSample]
    after: tuple[PairMapSample, PairMapSample]
    within_before: float
    within_after: float
    between: float
    direct: float
    swapped: float

    @property
    def n_pairs(self) -> int:
        return len(self.before[0].values)

    @property
    def within(self) -> float:
        return (self.within_before + self.within_after) / 2

    @property
    def excess(self) -> float:
        """Mean of both split products, algebraically between minus within."""
        return (self.direct + self.swapped) / 2


def _sample(sample, observable, size):
    if not isinstance(sample, PairMapSample) or not isinstance(sample.values, Mapping):
        raise TypeError("supply PairMapSample objects with pair mappings")
    runs = _sequence(sample.runs, "run identifiers")
    for label in runs:
        _text(label, "run identifier")
    if not runs or not sample.values:
        raise ValueError("supply at least one run and one observed pair per sample")
    values = {}
    for key, value in sample.values.items():
        pair = tuple(sorted(_atoms(_sequence(key, "pair"), "pair", size)))
        if len(pair) != 2 or pair in values:
            raise ValueError("use distinct unordered atom pairs")
        if observable == "coassignment":
            if not isinstance(value, bool):
                raise TypeError("supply boolean coassignments on supported pairs")
        else:
            value = _finite(value, "signed correlation")
            if not -1 <= value <= 1:
                raise ValueError("correlations must lie in [-1, 1]")
        values[pair] = value
    return PairMapSample(runs, values)


def compare_pair_variation(
    before: Sequence[PairMapSample],
    after: Sequence[PairMapSample],
    *,
    reference: ReceptorContext,
    observable: _Observable,
    provenance: str,
) -> PairVariation:
    """Compare a condition shift with variation between samples of each condition.

    Supply two equally sized, disjoint groups of runs per condition. Use
    globally distinct run identifiers and the same nonempty set of reference
    pairs. No values are inferred for disconnected pairs. The caller checks
    independence, preparation and how the scored pairs were selected.

    Compare signed correlations, their magnitudes after averaging runs,
    or binary community coassignment. Weight pairs equally. Within each
    condition compare A with B. Between conditions average over all four
    combinations. Also report the mean product of disjoint after-minus-
    before differences, first matching A with A and B with B, then A with
    B and B with A. Averaging these products removes the pairing choice.
    All quantities are dimensionless. No significance test is performed.
    """
    if not isinstance(reference, ReceptorContext):
        raise TypeError("supply a ReceptorContext")
    _text(provenance, "pair-map provenance")
    if observable not in ("signed", "magnitude", "coassignment"):
        raise ValueError("unknown pair observable")
    left, right = _sequence(before, "before samples"), _sequence(after, "after samples")
    if len(left) != 2 or len(right) != 2:
        raise ValueError("supply two samples per condition")
    samples = tuple(
        _sample(s, observable, len(reference.atom_groups)) for s in left + right
    )
    runs = [label for s in samples for label in s.runs]
    if len({len(s.runs) for s in samples}) != 1 or len(set(runs)) != len(runs):
        raise ValueError("require equally sized samples and globally disjoint runs")
    axis = samples[0].values.keys()
    if any(s.values.keys() != axis for s in samples[1:]):
        raise ValueError("all maps must cover the same atom pairs")
    transform = abs if observable == "magnitude" else float
    rows = [tuple(transform(s.values[pair]) for s in samples) for pair in axis]
    return PairVariation(
        reference,
        observable,
        provenance,
        samples[:2],
        samples[2:],
        fmean((a - b) ** 2 for a, b, _, _ in rows),
        fmean((c - d) ** 2 for _, _, c, d in rows),
        fmean(
            ((c - a) ** 2 + (d - a) ** 2 + (c - b) ** 2 + (d - b) ** 2) / 4
            for a, b, c, d in rows
        ),
        fmean((c - a) * (d - b) for a, b, c, d in rows),
        fmean((d - a) * (c - b) for a, b, c, d in rows),
        attribution=record(
            "compare_pair_variation",
            (SPLIT_DISTANCE, "product of disjoint condition contrasts, equation 8"),
            (
                MEAN_SPLIT_DISTANCE,
                "crossvalidated squared Euclidean distance per pair, equation 5",
            ),
        ),
    )
