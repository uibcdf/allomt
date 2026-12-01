"""Evaluate candidate rankings against independently mapped reference sites."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from typing import Literal

from .design_workflow import DesignAnalysis
from .site_assessment import _index


@dataclass(frozen=True)
class ReferenceMapping:
    """One correspondence of the reported site to the prepared receptor."""

    label: str
    source: str
    expected_groups: int
    mapped_groups: tuple[int, ...]

    @property
    def coverage(self) -> float:
        """Fraction of the experimentally defined groups present on the prepared receptor."""
        return len(self.mapped_groups) / self.expected_groups


@dataclass(frozen=True)
class CandidateOverlap:
    """Overlap with one qualified mapping, computed on mapped groups."""

    site_id: str
    mapping: str
    overlap_groups: tuple[int, ...]
    mapped_reference_recall: float
    jaccard: float


@dataclass(frozen=True)
class RankingRecovery:
    """Recovery of the independently selected best-overlap candidates."""

    method: str
    outcome: Literal[
        "reference_unresolved", "not_detected", "unranked", "rank_miss", "recovered"
    ]
    best_rank: int | None


@dataclass(frozen=True)
class SiteRecovery:
    """Localization, mapping coverage and rankings for one reference site."""

    references: tuple[ReferenceMapping, ...]
    eligible_mappings: tuple[str, ...]
    overlaps: tuple[CandidateOverlap, ...]
    matched_sites: tuple[str, ...]
    rankings: tuple[RankingRecovery, ...]
    top_k: int
    min_reference_coverage: float
    min_jaccard: float


def _check_references(references, group_axis):
    labels = set()
    checked = []
    for reference in references:
        if (
            not isinstance(reference.label, str)
            or not reference.label.strip()
            or reference.label in labels
        ):
            raise ValueError("reference mapping labels must be unique and nonempty")
        if not isinstance(reference.source, str) or not reference.source.strip():
            raise ValueError("each reference mapping must record its source")
        count = _index(reference.expected_groups, "expected_groups")
        groups = tuple(
            _index(group, "mapped_groups") for group in reference.mapped_groups
        )
        if (
            not count
            or len(set(groups)) != len(groups)
            or len(groups) > count
            or not set(groups) <= group_axis
        ):
            raise ValueError(
                "mapped groups must be distinct receptor groups within the expected reference size"
            )
        labels.add(reference.label)
        checked.append(
            ReferenceMapping(reference.label, reference.source, count, groups)
        )
    return tuple(checked)


def _recovery(method, ranks, matches, eligible, top_k):
    if not eligible:
        return RankingRecovery(method, "reference_unresolved", None)
    if not matches:
        return RankingRecovery(method, "not_detected", None)
    found = [ranks[site] for site in matches if ranks[site] is not None]
    if not found:
        return RankingRecovery(method, "unranked", None)
    rank = min(found)
    return RankingRecovery(method, "recovered" if rank <= top_k else "rank_miss", rank)


def _additional_rankings(analysis, methods):
    site_ids = {site.site_id for site in analysis.candidates}
    checked = {}
    for method, ranks in methods.items():
        if (
            not isinstance(method, str)
            or not method.strip()
            or method in analysis.ranks
        ):
            raise ValueError("additional rankings must use new, nonempty method labels")
        if ranks.keys() != site_ids:
            raise ValueError("each additional ranking must use the same candidate IDs")
        entries = {
            site: None if rank is None else _index(rank, "additional rank")
            for site, rank in ranks.items()
        }
        if 0 in entries.values():
            raise ValueError("additional ranked positions must be positive")
        checked[method] = entries
    return checked


def evaluate_site_recovery(
    analysis: DesignAnalysis,
    references: Iterable[ReferenceMapping],
    *,
    top_k: int = 3,
    min_reference_coverage: float = 0.5,
    min_jaccard: float = 0.0,
    additional_rankings: Mapping[str, Mapping[str, int | None]] | None = None,
) -> SiteRecovery:
    """Measure localization and rank with one or more equivalent reference mappings.

    References use original receptor group indices and retain the total number
    of experimentally defined groups before mapping. The caller fixes the
    correspondence and thresholds independently of the ranking. An empty set
    of references or insufficient mapped coverage leaves recovery unresolved.

    A qualified mapping must have at least one mapped group. Score positive
    overlap between candidate and mapped reference groups by Jaccard similarity.
    All candidates tied at the largest positive Jaccard at or above the
    threshold are matches for every method. A rank at or above the cutoff in
    priority (``rank <= top_k``) recovers the reference. Tied ranks can include
    more than ``top_k`` candidates. Unlabeled pockets remain unlabeled. Optional
    additional methods must report the same candidate IDs, including explicit
    ``None`` entries for unranked or excluded candidates.
    """
    cutoff = _index(top_k, "top_k")
    if not cutoff:
        raise ValueError("top_k must be positive")
    if not 0.0 <= min_reference_coverage <= 1.0 or not 0.0 <= min_jaccard <= 1.0:
        raise ValueError("coverage and Jaccard thresholds must lie within [0, 1]")
    group_axis = set(analysis.receptor.atom_groups) - {None}
    references = _check_references(references, group_axis)
    eligible = tuple(
        reference
        for reference in references
        if reference.mapped_groups and reference.coverage >= min_reference_coverage
    )

    overlaps = []
    for reference in eligible:
        groups = set(reference.mapped_groups)
        for site in analysis.candidates:
            intersection = groups.intersection(site.groups)
            overlaps.append(
                CandidateOverlap(
                    site.site_id,
                    reference.label,
                    tuple(sorted(intersection)),
                    len(intersection) / len(groups),
                    len(intersection) / len(groups.union(site.groups)),
                )
            )
    best = max((row.jaccard for row in overlaps), default=0.0)
    matches = tuple(
        dict.fromkeys(
            row.site_id
            for row in overlaps
            if row.jaccard == best and best > 0.0 and best >= min_jaccard
        )
    )
    methods = analysis.ranks
    if additional_rankings is not None:
        methods = methods | _additional_rankings(analysis, additional_rankings)
    rankings = tuple(
        _recovery(method, ranks, matches, eligible, cutoff)
        for method, ranks in methods.items()
    )
    return SiteRecovery(
        references,
        tuple(reference.label for reference in eligible),
        tuple(overlaps),
        matches,
        rankings,
        cutoff,
        min_reference_coverage,
        min_jaccard,
    )
