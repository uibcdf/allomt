"""Summarize case-wise structural recovery and paired rank comparisons."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from .site_assessment import _index
from .site_recovery import InterfaceSiteRecovery, SiteRecovery

_OUTCOMES = (
    "recovered",
    "rank_miss",
    "unranked",
    "not_detected",
    "reference_unresolved",
    "failed",
)


@dataclass(frozen=True)
class PanelMethodRecovery:
    """Structural coverage and top-k recovery with explicit case denominators."""

    method: str
    cases_by_outcome: dict[str, tuple[str, ...]]
    resolved_references: int
    available_ranks: int
    recovered: int
    recovery_fraction: float | None
    recovery_among_ranked: float | None


@dataclass(frozen=True)
class PairedRank:
    """Both methods' reference ranks on a case where both ranks exist."""

    case: str
    baseline_rank: int
    method_rank: int


@dataclass(frozen=True)
class PairedRankComparison:
    """Paired ranks and the asymmetric availability of comparison ranks."""

    method: str
    baseline: str
    paired: tuple[PairedRank, ...]
    better: int
    tied: int
    worse: int
    only_method_ranked: tuple[str, ...]
    only_baseline_ranked: tuple[str, ...]


@dataclass(frozen=True)
class RecoveryPanelSummary:
    """Descriptive evaluation over a fixed set of structurally referenced cases."""

    top_k: int
    cases: tuple[str, ...]
    methods: tuple[PanelMethodRecovery, ...]
    paired: tuple[PairedRankComparison, ...]


def _method_summary(method, records):
    outcomes = {name: [] for name in _OUTCOMES}
    for case, entries in records.items():
        outcome = "failed" if entries is None else entries[method].outcome
        outcomes[outcome].append(case)
    recovered = len(outcomes["recovered"])
    ranked = recovered + len(outcomes["rank_miss"])
    resolved = ranked + len(outcomes["unranked"]) + len(outcomes["not_detected"])
    return PanelMethodRecovery(
        method,
        {key: tuple(labels) for key, labels in outcomes.items()},
        resolved,
        ranked,
        recovered,
        recovered / resolved if resolved else None,
        recovered / ranked if ranked else None,
    )


def _pair_summary(method, baseline, records):
    paired, only_method, only_baseline = [], [], []
    for case, entries in records.items():
        if entries is None:
            continue
        left, right = entries[baseline].best_rank, entries[method].best_rank
        if left is not None and right is not None:
            paired.append(PairedRank(case, left, right))
        elif right is not None:
            only_method.append(case)
        elif left is not None:
            only_baseline.append(case)
    return PairedRankComparison(
        method,
        baseline,
        tuple(paired),
        sum(row.method_rank < row.baseline_rank for row in paired),
        sum(row.method_rank == row.baseline_rank for row in paired),
        sum(row.method_rank > row.baseline_rank for row in paired),
        tuple(only_method),
        tuple(only_baseline),
    )


def summarize_recovery_panel(
    cases: Mapping[str, SiteRecovery | None],
    *,
    methods: Sequence[str],
    baseline: str,
    top_k: int,
) -> RecoveryPanelSummary:
    """Aggregate comparable recovery outcomes and expose rank availability.

    All supplied case results must use the declared methods and the same
    recovery criteria, including the per-subunit rule and its recall floor.
    Use ``None`` for a case that failed before recovery
    evaluation. The overall recovery fraction uses every resolved reference,
    including detection misses and unranked matches. The conditional fraction
    uses cases with an available rank. Both are None with a zero denominator.
    Pairwise better, tied and worse counts require a rank from both methods.
    """
    cutoff = _index(top_k, "top_k")
    if not cutoff:
        raise ValueError("top_k must be positive")
    methods = tuple(methods)
    if (
        not methods
        or any(not isinstance(method, str) or not method.strip() for method in methods)
        or len(set(methods)) != len(methods)
        or baseline not in methods
    ):
        raise ValueError("supply distinct method labels including the baseline")
    if not cases or any(
        not isinstance(case, str) or not case.strip() for case in cases
    ):
        raise ValueError("supply at least one labeled case")

    records = {}
    criteria = set()
    for case, result in cases.items():
        if result is None:
            records[case] = None
            continue
        criteria.add(
            (
                result.top_k,
                result.min_reference_coverage,
                result.min_jaccard,
                result.min_subunit_recall
                if isinstance(result, InterfaceSiteRecovery)
                else None,
            )
        )
        if result.top_k != cutoff or len(criteria) > 1:
            raise ValueError("all cases must use the same recovery criteria")
        ranks = {row.method: row for row in result.rankings}
        if ranks.keys() != set(methods) or len(ranks) != len(result.rankings):
            raise ValueError(
                "each evaluated case must report the declared methods once"
            )
        records[case] = ranks

    return RecoveryPanelSummary(
        cutoff,
        tuple(cases),
        tuple(_method_summary(method, records) for method in methods),
        tuple(
            _pair_summary(method, baseline, records)
            for method in methods
            if method != baseline
        ),
    )
