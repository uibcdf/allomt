"""Compare discrete reporter dependence under an allosteric intervention."""

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Set
from dataclasses import dataclass
from itertools import permutations, product
from math import fsum, isclose, log2
from numbers import Integral
from typing import Literal

from ._ackredit import CitedResult, record
from ._references import BLOCK_PERMUTATION, INFORMATION
from .functional_modulation import _text


@dataclass(frozen=True)
class ReporterPairContext:
    """Shared target, categorical definitions and sampling protocol for X, Y and Z."""

    target: str
    first: str
    second: str
    driver: str
    conditions: str
    sampling: str

    def __post_init__(self):
        for field in ("target", "first", "second", "driver", "conditions", "sampling"):
            _text(getattr(self, field), field)
        if len({self.first, self.second, self.driver}) != 3:
            raise ValueError("define two distinct reporters and a separate driver")


@dataclass(frozen=True)
class ReporterBlock:
    """One independent block of synchronous, time-ordered categorical labels."""

    context: ReporterPairContext
    block_id: str
    modulator: str | None
    first: tuple[int, ...]
    second: tuple[int, ...]
    driver: tuple[int, ...]
    provenance: str

    def __post_init__(self):
        if not isinstance(self.context, ReporterPairContext):
            raise TypeError("reporter block requires a ReporterPairContext")
        _text(self.block_id, "block identity")
        _text(self.provenance, "block provenance")
        if self.modulator is not None:
            _text(self.modulator, "modulator")
        for field in ("first", "second", "driver"):
            labels = getattr(self, field)
            if isinstance(labels, (Mapping, Set)):
                raise TypeError("supply labels in time order")
            values = tuple(labels)
            if not values or any(
                isinstance(v, bool) or not isinstance(v, Integral) or v < 0
                for v in values
            ):
                raise ValueError(
                    "supply nonempty sequences of nonnegative integer labels"
                )
            object.__setattr__(self, field, tuple(map(int, values)))
        if not len(self.first) == len(self.second) == len(self.driver):
            raise ValueError(
                "reporter and driver labels must share the same frame axis"
            )


@dataclass(frozen=True)
class BlockPermutationTest:
    """Exact inclusive tail, or the reason no permutations were performed."""

    status: Literal["not_requested", "no_exchanges", "over_budget", "exact"]
    permutations: int = 0
    extreme: int | None = None

    @property
    def p_value(self) -> float | None:
        return None if self.extreme is None else self.extreme / self.permutations


@dataclass(frozen=True)
class StateInformation:
    """Empirical dependence between the reporters within one driver state."""

    state: int
    frames: int
    bits: float


@dataclass(frozen=True)
class ReporterDependence:
    """Pooled mutual information and the observed frequency-weighted conditional value."""

    frames: int
    marginal_bits: float
    conditional_bits: float
    by_driver: tuple[StateInformation, ...]
    conditional_test: BlockPermutationTest


@dataclass(frozen=True)
class ReporterDependenceComparison(CitedResult):
    """Treated minus reference dependence, including an optional paired comparison."""

    context: ReporterPairContext
    modulator: str
    blocks: tuple[ReporterBlock, ...]
    reference: ReporterDependence
    treated: ReporterDependence
    marginal_change_bits: float
    conditional_change_bits: float
    standardized_change_bits: float | None
    unshared_states: tuple[int, ...]
    paired_test: BlockPermutationTest


def _information(joint):
    left, right = Counter(), Counter()
    for (x, y), count in joint.items():
        left[x] += count
        right[y] += count
    size = joint.total()
    bits = (
        fsum(n * log2((n * size) / (left[x] * right[y])) for (x, y), n in joint.items())
        / size
    )
    return max(0.0, bits)  # The exact result is nonnegative.


def _tables(blocks, order):
    tables = defaultdict(Counter)
    for block, index in zip(blocks, order, strict=True):
        for x, y, z in zip(
            block.first, blocks[index].second, block.driver, strict=True
        ):
            tables[z][x, y] += 1
    return tables


def _states(tables):
    return tuple(
        StateInformation(z, table.total(), _information(table))
        for z, table in sorted(tables.items())
    )


def _conditional(states):
    return fsum(row.frames * row.bits for row in states) / sum(
        row.frames for row in states
    )


def _tail(observed, scores):
    total = extreme = 0
    for value in scores:
        total += 1
        if value >= observed or isclose(value, observed, rel_tol=1e-12, abs_tol=1e-14):
            extreme += 1
    return BlockPermutationTest("exact", total, extreme)


def _orders(order, groups, depth=0):
    # Stream the Cartesian product without materializing factorial-sized pools.
    if depth == len(groups):
        yield order
        return
    indices = groups[depth]
    for choice in permutations(indices):
        for index, source in zip(indices, choice, strict=True):
            order[index] = source
        yield from _orders(order, groups, depth + 1)


def _shuffle(blocks, observed, budget):
    if not budget:
        return BlockPermutationTest("not_requested")
    traces = defaultdict(list)
    size = 1
    for index, block in enumerate(blocks):
        group = traces[block.driver]
        group.append(index)
        size *= len(group)
        if size > budget:
            return BlockPermutationTest("over_budget")
    groups = [group for group in traces.values() if len(group) > 1]
    if not groups:
        return BlockPermutationTest("no_exchanges")
    orders = _orders(list(range(len(blocks))), groups)
    return _tail(
        observed, (_conditional(_states(_tables(blocks, order))) for order in orders)
    )


def _measure(blocks, budget):
    tables = _tables(blocks, range(len(blocks)))
    pooled = Counter()
    for table in tables.values():
        pooled.update(table)
    states = _states(tables)
    conditional = _conditional(states)
    return ReporterDependence(
        pooled.total(),
        _information(pooled),
        conditional,
        states,
        _shuffle(blocks, conditional, budget),
    )


def _paired_tail(reference, treated, observed, budget):
    if not budget:
        return BlockPermutationTest("not_requested")
    if len(reference) >= budget.bit_length():
        return BlockPermutationTest("over_budget")

    def scores():
        for swaps in product((0, 1), repeat=len(reference)):
            left, right = [], []
            for a, b, swap in zip(reference, treated, swaps, strict=True):
                left.append(b if swap else a)
                right.append(a if swap else b)
            first = _conditional(_states(_tables(left, range(len(left)))))
            second = _conditional(_states(_tables(right, range(len(right)))))
            yield abs(second - first)

    return _tail(abs(observed), scores())


def _standardize(reference, treated):
    before = {row.state: row for row in reference.by_driver}
    after = {row.state: row for row in treated.by_driver}
    missing = tuple(sorted(before.keys() ^ after.keys()))
    if missing:
        return None, missing
    # Give the two conditions equal influence on the common state weights.
    change = fsum(
        (before[z].frames / reference.frames + after[z].frames / treated.frames)
        * (after[z].bits - before[z].bits)
        / 2
        for z in before
    )
    return change, ()


def compare_reporter_dependence(
    context: ReporterPairContext,
    *,
    modulator: str,
    blocks: Iterable[ReporterBlock],
    paired: bool = False,
    test_within: bool = True,
    max_permutations: int = 0,
) -> ReporterDependenceComparison:
    """Compare discrete I(X;Y) and I(X;Y|Z) in bits across an intervention.

    Use fixed state definitions and complete synchronous labels. Frames have
    equal weight. The standardized contrast uses the mean of the two observed
    Z distributions and requires shared support. Plug-in information estimates
    are descriptive and can be biased in sparse tables.

    A positive max_permutations requests exact tests, bounded separately.
    Within each condition the null exchanges entire Y traces between
    independent blocks with identical Z traces. Declare exchangeability
    before use. With paired=True, matching IDs also allow whole-condition
    swaps within independent pairs for the two-sided raw conditional change.
    Set test_within=False if only exchanges within pairs are justified.
    Neither test establishes a causal route.
    """
    if not isinstance(context, ReporterPairContext):
        raise TypeError("supply a ReporterPairContext")
    _text(modulator, "modulator")
    if not isinstance(paired, bool):
        raise TypeError("paired must be boolean")
    if not isinstance(test_within, bool):
        raise TypeError("test_within must be boolean")
    if (
        isinstance(max_permutations, bool)
        or not isinstance(max_permutations, Integral)
        or max_permutations < 0
    ):
        raise ValueError("max_permutations must be a nonnegative integer")
    budget = int(max_permutations)
    records = tuple(blocks)
    arms = {None: {}, modulator: {}}
    for block in records:
        if not isinstance(block, ReporterBlock):
            raise TypeError("each observation must be a ReporterBlock")
        if block.context != context or block.modulator not in arms:
            raise ValueError("blocks must share definitions and declared conditions")
        arm = arms[block.modulator]
        if block.block_id in arm:
            raise ValueError("duplicate block identity within a condition")
        arm[block.block_id] = block
    before, after = arms[None], arms[modulator]
    if not before or not after:
        raise ValueError("supply at least one block per condition")
    if paired and (
        before.keys() != after.keys()
        or any(len(before[k].driver) != len(after[k].driver) for k in before)
    ):
        raise ValueError("paired blocks must match in identity and length")
    left = tuple(before.values())
    right = tuple(after[k] for k in before) if paired else tuple(after.values())
    within_budget = budget if test_within else 0
    reference = _measure(left, within_budget)
    treated = _measure(right, within_budget)
    change = treated.conditional_bits - reference.conditional_bits
    standardized, missing = _standardize(reference, treated)
    test = _paired_tail(left, right, change, budget if paired else 0)
    criteria = [
        (INFORMATION, "discrete mutual information and conditional mutual information")
    ]
    if any(
        t.status == "exact"
        for t in (reference.conditional_test, treated.conditional_test, test)
    ):
        criteria.append(
            (BLOCK_PERMUTATION, "permutation restricted to exchangeable blocks")
        )
    return ReporterDependenceComparison(
        context,
        modulator,
        records,
        reference,
        treated,
        treated.marginal_bits - reference.marginal_bits,
        change,
        standardized,
        missing,
        test,
        attribution=record("compare_reporter_dependence", *criteria),
    )
