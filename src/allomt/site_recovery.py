"""Evaluate candidate rankings against independently mapped reference sites."""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from numbers import Real
from typing import Literal

from ._ackredit import CitedResult, record
from ._references import JACCARD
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
class InterfaceOverlap(CandidateOverlap):
    """One pocket against one correspondence, including one-sided hits."""

    candidate_size: int
    mapped_recall_by_subunit: dict[str, float]

    @property
    def weakest_subunit_recall(self) -> float:
        """Smallest fraction of mapped groups recovered on any required subunit."""
        return min(self.mapped_recall_by_subunit.values())

    @property
    def covers_all_subunits(self) -> bool:
        """Whether this pocket hits at least one mapped group on every side."""
        return all(self.mapped_recall_by_subunit.values())


@dataclass(frozen=True)
class RankingRecovery:
    """Recovery of the independently selected best-overlap candidates."""

    method: str
    outcome: Literal[
        "reference_unresolved", "not_detected", "unranked", "rank_miss", "recovered"
    ]
    best_rank: int | None


@dataclass(frozen=True)
class SiteRecovery(CitedResult):
    """Localization, mapping coverage and rankings for one reference site."""

    references: tuple[ReferenceMapping, ...]
    eligible_mappings: tuple[str, ...]
    overlaps: tuple[CandidateOverlap, ...]
    matched_sites: tuple[str, ...]
    rankings: tuple[RankingRecovery, ...]
    top_k: int
    min_reference_coverage: float
    min_jaccard: float


@dataclass(frozen=True)
class InterfaceSiteRecovery(SiteRecovery):
    """Recovery requiring every subunit, retaining even unresolved mappings."""

    overlaps: tuple[InterfaceOverlap, ...]
    required_subunits: dict[str, dict[str, tuple[int | None, ...]]]
    coverage_by_subunit: dict[str, dict[str, float]]
    min_subunit_recall: float = 0.0

    @property
    def qualifying_overlaps(self) -> tuple[InterfaceOverlap, ...]:
        """Candidate and mapping pairs passing all filters before maximization."""
        return _qualifying_overlaps(
            self.overlaps, self.min_jaccard, self.min_subunit_recall
        )


def _qualifying_overlaps(overlaps, min_jaccard, min_subunit_recall):
    return tuple(
        row
        for row in overlaps
        if row.jaccard > 0
        and row.jaccard >= min_jaccard
        and (
            not isinstance(row, InterfaceOverlap)
            or (
                row.covers_all_subunits
                and row.weakest_subunit_recall >= min_subunit_recall
            )
        )
    )


def _check_subunits(references, required):
    if not isinstance(required, Mapping) or required.keys() != {
        ref.label for ref in references
    }:
        raise ValueError("required_subunits must cover exactly the reference mappings")
    checked = {}
    coverage = {}
    for ref in references:
        parts = required[ref.label]
        if not isinstance(parts, Mapping) or len(parts) < 2:
            raise ValueError("each interface mapping requires at least two subunits")
        subunits = {}
        for label, positions in parts.items():
            if not isinstance(label, str) or not label.strip():
                raise ValueError("each subunit must have a nonempty label")
            if (
                not isinstance(positions, Sequence)
                or not positions
                or isinstance(positions, (str, bytes))
            ):
                raise ValueError("each subunit needs a nonempty sequence of positions")
            subunits[label] = tuple(
                None if g is None else _index(g, "subunit group") for g in positions
            )
        groups = [g for values in subunits.values() for g in values if g is not None]
        if (
            sum(map(len, subunits.values())) != ref.expected_groups
            or len(groups) != len(ref.mapped_groups)
            or set(groups) != set(ref.mapped_groups)
        ):
            raise ValueError(
                "subunits must partition all reference positions, including unmapped ones"
            )
        checked[ref.label] = subunits
        coverage[ref.label] = {
            label: sum(g is not None for g in positions) / len(positions)
            for label, positions in subunits.items()
        }
    return checked, coverage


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
    required_subunits: Mapping[str, Mapping[str, Sequence[int | None]]] | None = None,
    min_subunit_recall: float = 0.0,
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

    For an interface, pass ``required_subunits`` keyed by mapping label, then
    by subunit label. Each sequence contains one original receptor group
    index or ``None`` per expected position, e.g. ``{"direct": {"A": (4, None),
    "B": (9,)}}``. The subunits must partition each reference. Every subunit
    must map at least one group and meet ``min_reference_coverage``. Restrict
    the maximum to pockets hitting every subunit in one eligible mapping.
    Callers establish subunit identity. A group index alone carries no chain
    information. Subunit recall uses mapped groups as its denominator.
    Each subunit must also reach the inclusive ``min_subunit_recall``
    fraction in [0, 1]. Zero retains the one-hit rule. A positive fraction
    requires ``required_subunits``. Insufficient recall rejects a pocket
    without changing whether the reference could be mapped.
    Return an InterfaceSiteRecovery with per-subunit mapping coverage and
    InterfaceOverlap rows, including rejected pockets. Without this option
    the original SiteRecovery result and whole-reference criteria apply.
    """
    cutoff = _index(top_k, "top_k")
    if not cutoff:
        raise ValueError("top_k must be positive")
    if not 0.0 <= min_reference_coverage <= 1.0 or not 0.0 <= min_jaccard <= 1.0:
        raise ValueError("coverage and Jaccard thresholds must lie within [0, 1]")
    if (
        isinstance(min_subunit_recall, bool)
        or not isinstance(min_subunit_recall, Real)
        or not 0.0 <= min_subunit_recall <= 1.0
    ):
        raise ValueError("min_subunit_recall must be a fraction in [0, 1]")
    if min_subunit_recall > 0 and required_subunits is None:
        raise ValueError("positive min_subunit_recall requires required_subunits")
    min_subunit_recall = float(min_subunit_recall)
    group_axis = set(analysis.receptor.atom_groups) - {None}
    references = _check_references(references, group_axis)
    subunits, coverage = {}, {}
    if required_subunits is not None:
        subunits, coverage = _check_subunits(references, required_subunits)
    eligible = tuple(
        reference
        for reference in references
        if reference.mapped_groups
        and reference.coverage >= min_reference_coverage
        and all(
            fraction > 0 and fraction >= min_reference_coverage
            for fraction in coverage.get(reference.label, {}).values()
        )
    )

    overlaps = []
    for reference in eligible:
        groups = set(reference.mapped_groups)
        parts = {
            label: set(positions) - {None}
            for label, positions in subunits.get(reference.label, {}).items()
        }
        for site in analysis.candidates:
            pocket = set(site.groups)
            intersection = groups & pocket
            values = (
                site.site_id,
                reference.label,
                tuple(sorted(intersection)),
                len(intersection) / len(groups),
                len(intersection) / len(groups | pocket),
            )
            if parts:
                recalls = {
                    label: len(part & pocket) / len(part)
                    for label, part in parts.items()
                }
                overlaps.append(InterfaceOverlap(*values, len(pocket), recalls))
            else:
                overlaps.append(CandidateOverlap(*values))
    qualifying = _qualifying_overlaps(overlaps, min_jaccard, min_subunit_recall)
    best = max((row.jaccard for row in qualifying), default=0.0)
    matches = tuple(
        dict.fromkeys(row.site_id for row in qualifying if row.jaccard == best)
    )
    methods = analysis.ranks
    if additional_rankings is not None:
        methods = methods | _additional_rankings(analysis, additional_rankings)
    rankings = tuple(
        _recovery(method, ranks, matches, eligible, cutoff)
        for method, ranks in methods.items()
    )
    result = (
        references,
        tuple(reference.label for reference in eligible),
        tuple(overlaps),
        matches,
        rankings,
        cutoff,
        min_reference_coverage,
        min_jaccard,
    )
    credit = record(
        "evaluate_site_recovery", (JACCARD, "intersection over union of mapped groups")
    )
    if required_subunits is not None:
        return InterfaceSiteRecovery(
            *result, subunits, coverage, min_subunit_recall, attribution=credit
        )
    return SiteRecovery(*result, attribution=credit)
