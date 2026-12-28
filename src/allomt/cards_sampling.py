"""Small-sample inference for a prespecified CARDS dihedral pair."""

from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from itertools import combinations_with_replacement, permutations
from math import comb, factorial, fsum, log2, prod, sqrt
from typing import Literal, get_args

from ._ackredit import CitedResult, record
from ._references import BLOCK_PERMUTATION, BOOTSTRAP
from .cards import (
    CardsPair,
    CardsTrajectory,
    _counts,
    _criteria,
    _dynamics,
    _from_counts,
    _pair,
    _prepare,
    _rotamers,
)
from .functional_modulation import _text
from .reporter_dependence import _at_least, _budget

_Term = Literal[
    "structural_all", "ss", "sd", "ds", "dd", "disorder_mediated", "holistic"
]


@dataclass(frozen=True)
class CardsResampling:
    """An exact empirical distribution summary, or why it is unavailable.

    Counts refer to ordered draws including multiplicities. Fits count
    evaluations after grouping equivalent bootstrap draws. Only a complete
    permutation distribution has an inclusive upper tail.
    """

    status: Literal[
        "not_requested",
        "single_replicate",
        "no_overlap",
        "constant",
        "over_budget",
        "incomplete",
        "exact",
    ]
    fits: int = 0
    draws: int = 0
    missing: int = 0
    constant: int = 0
    frame_range: tuple[int, int] | None = None
    mean: float | None = None
    std: float | None = None
    extreme: int | None = None

    @property
    def p_value(self) -> float | None:
        return None if self.extreme is None else self.extreme / self.draws


@dataclass(frozen=True)
class CardsSampling(CitedResult):
    """Normalized CARDS score and whole-replicate sampling diagnostics."""

    replicates: tuple[CardsTrajectory, ...]
    likelihood_cutoff: float
    pair: CardsPair
    term: _Term
    max_permutations: int
    max_bootstrap_fits: int
    permutation: CardsResampling
    bootstrap: CardsResampling

    @property
    def observed(self) -> float | None:
        return _score(self.pair, self.term)[0]


def _score(pair, term):
    if term == "holistic":
        channels = (pair.ss, pair.sd, pair.ds, pair.dd)
    elif term == "disorder_mediated":
        channels = (pair.sd, pair.ds, pair.dd)
    else:
        channels = (getattr(pair, term),)
    if channels[0] is None:
        return None, 0, False
    value = channels[0].normalized if len(channels) == 1 else getattr(pair, term)
    return value, channels[0].frames, not any(c.both_vary for c in channels)


def _summarize(samples, term, observed=None):
    counts = Counter()
    draws = missing = constant = fits = 0
    low, high = None, 0
    for pair, weight in samples:
        value, frames, fixed = _score(pair, term)
        fits += 1
        draws += weight
        low = frames if low is None else min(low, frames)
        high = max(high, frames)
        if value is None:
            missing += weight
        else:
            counts[value] += weight
            constant += weight * fixed
    if missing:
        # Dropping unscorable draws changes both reference distributions.
        return CardsResampling(
            "incomplete", fits, draws, missing, constant, (low, high)
        )
    origin = next(iter(counts))
    mean = origin + fsum((v - origin) * n for v, n in counts.items()) / draws
    variance = fsum(n * (v - mean) ** 2 for v, n in counts.items()) / draws
    extreme = None
    if observed is not None:
        extreme = sum(n for v, n in counts.items() if _at_least(v, observed))
    return CardsResampling(
        "exact", fits, draws, 0, constant, (low, high), mean, sqrt(variance), extreme
    )


def _permuted(left, right, capacity):
    # Every marginal trajectory occurs once. Pooled waits and all complete
    # intervals stay fixed, but the overlap must be recomputed per pairing.
    # Scan each trajectory pairing once, then pool counts before taking MI.
    tables = [
        [_counts((a,), (b,)) for b in right.assignments] for a in left.assignments
    ]
    for order in permutations(range(len(tables))):
        totals = tuple(Counter() for _ in tables[0][0])
        for i, j in enumerate(order):
            for total, table in zip(totals, tables[i][j], strict=True):
                total.update(table)
        yield _from_counts(left.name, right.name, capacity, totals), 1


def _bootstrap(segments, assigned, cutoff, capacity):
    n = len(segments)
    orders = factorial(n)
    for order in combinations_with_replacement(range(n), n):
        weight = orders // prod(factorial(k) for k in Counter(order).values())
        sample = tuple(segments[i] for i in order)
        # Only the original core visits are invariant under resampling.
        left, right = (
            _dynamics(name, sample, [rows[i] for i in order], cutoff)
            for name, rows in assigned.items()
        )
        yield _pair(left, right, capacity), weight


def _skip(budget, n, value, constant, *, bootstrap=False):
    if not budget:
        return CardsResampling("not_requested")
    if n < 2:
        return CardsResampling("single_replicate")
    if value is None:
        return CardsResampling("no_overlap")
    if constant:
        return CardsResampling("constant")
    # Both counts are at least 2**(n-1). Avoid enormous integers for
    # oversized inputs before evaluating the exact work requirement.
    if (
        n > budget.bit_length()
        or (comb(2 * n - 1, n) if bootstrap else factorial(n)) > budget
    ):
        return CardsResampling("over_budget")
    return None


def assess_cards_sampling(
    replicates: Iterable[CardsTrajectory],
    *,
    first: str,
    second: str,
    term: _Term,
    likelihood_cutoff: float = 3.0,
    max_permutations: int = 0,
    max_bootstrap_fits: int = 0,
) -> CardsSampling:
    """Assess one prespecified CARDS score on independent trajectories.

    Supply one equal-length, time-aligned segment per independent draw from
    the same protocol. Request permutations only if entire second-dihedral
    traces are exchangeable across replicates under the null. A positive
    budget permits full enumeration up to that many fits. The bootstrap
    samples paired replicates with replacement and refits dynamical regimes.

    Choose structural_all, ss, sd, ds, dd, disorder_mediated or holistic.
    Values use the normalized channel scores. The tail tests the observed
    pairing, without correction for searching multiple pairs or terms.
    """
    _text(first, "first dihedral")
    _text(second, "second dihedral")
    if term not in get_args(_Term):
        raise ValueError("unknown CARDS term")
    perm_limit = _budget(max_permutations, "max_permutations")
    boot_limit = _budget(max_bootstrap_fits, "max_bootstrap_fits")
    segments, cutoff, rows = _prepare(replicates, likelihood_cutoff)
    if first == second or first not in rows[0] or second not in rows[0]:
        raise ValueError("select two distinct dihedrals present in the trajectories")
    if len({len(s.frame_indices) for s in segments}) != 1:
        raise ValueError("supply equal-length replicate trajectories")
    assigned = {
        name: tuple(_rotamers(row[name]) for row in rows) for name in (first, second)
    }
    capacity = log2(min(len(rows[0][name].centers) for name in assigned))
    left, right = (
        _dynamics(name, segments, traces, cutoff) for name, traces in assigned.items()
    )
    pair = _pair(left, right, capacity)
    value, _, constant = _score(pair, term)
    criteria = _criteria((left, right), (pair,))
    n = len(segments)
    null = _skip(perm_limit, n, value, constant)
    if null is None:
        null = _summarize(_permuted(left, right, capacity), term, value)
        criteria.append(
            (BLOCK_PERMUTATION, "permutation of whole second-dihedral traces")
        )
    bootstrap = _skip(boot_limit, n, value, constant, bootstrap=True)
    if bootstrap is None:
        bootstrap = _summarize(_bootstrap(segments, assigned, cutoff, capacity), term)
        criteria.append((BOOTSTRAP, "resampling paired trajectories with replacement"))
    return CardsSampling(
        segments,
        cutoff,
        pair,
        term,
        perm_limit,
        boot_limit,
        null,
        bootstrap,
        attribution=record("assess_cards_sampling", *criteria),
    )
