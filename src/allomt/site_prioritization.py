"""Prioritize mapped allosteric sites for a declared functional region."""

from collections.abc import Mapping
from dataclasses import dataclass
from statistics import fmean

from .site_assessment import SiteAssessment, SiteResponse


@dataclass(frozen=True)
class SitePriority:
    """Mechanical score and rank for one site under one model configuration."""

    site: SiteResponse
    mean_normalized_prs: float | None
    rank: int | None


@dataclass(frozen=True)
class ConfigurationPriorities:
    """One assessment and its site priorities, in rank order."""

    label: str
    assessment: SiteAssessment
    sites: tuple[SitePriority, ...]


@dataclass(frozen=True)
class SitePrioritization:
    """Site rankings over the same modeled receivers and candidate cohort."""

    receiver_atoms: tuple[int, ...]
    configurations: tuple[ConfigurationPriorities, ...]
    rank_ranges: dict[str, tuple[int, int]]
    unranked_sites: dict[str, str]


def _site_index(assessment, reference, reference_sites):
    if not assessment.normalized:
        raise ValueError("site prioritization requires self-normalized PRS")
    if assessment.receptor != reference.receptor:
        raise ValueError("all assessments must use the same prepared receptor context")
    if set(assessment.functional_atoms) != set(reference.functional_atoms):
        raise ValueError("all assessments must use the same functional atom selection")
    sites = {site.site_id: site for site in assessment.sites}
    if sites.keys() != reference_sites.keys() or any(
        set(site.site_atoms) != set(reference_sites[site_id].site_atoms)
        for site_id, site in sites.items()
    ):
        raise ValueError(
            "all assessments must use the same site IDs and atom selections"
        )
    return sites


def _normalized_mean(site, receiver_atoms):
    receivers = {receiver.atom_index: receiver for receiver in site.receivers}
    values = []
    for atom in receiver_atoms:
        receiver = receivers[atom]
        if (
            receiver.mean_normalized_prs is None
            or receiver.finite_normalized_pairs != receiver.off_diagonal_pairs
        ):
            return None
        values.append(receiver.mean_normalized_prs)
    return fmean(values) if values else None


def _score_ranks(scores):
    ranked = [site_id for site_id, score in scores.items() if score is not None]
    ranked.sort(key=scores.__getitem__, reverse=True)
    ranks = {}
    previous = None
    rank = 1
    for position, site_id in enumerate(ranked, start=1):
        score = scores[site_id]
        if score != previous:
            rank = position
        ranks[site_id] = rank
        previous = score
    ranks.update((site_id, None) for site_id, score in scores.items() if score is None)
    return ranks


def _rank_sites(sites, scores, unranked):
    ranks = _score_ranks(
        {site_id: None if site_id in unranked else scores[site_id] for site_id in sites}
    )
    return tuple(
        SitePriority(sites[site_id], scores[site_id], rank)
        for site_id, rank in ranks.items()
    )


def prioritize_sites(assessments: Mapping[str, SiteAssessment]) -> SitePrioritization:
    """Rank candidate sites by PRS response at a common functional region.

    Supply one or more labeled results from ``assess_sites`` for the same
    receptor, functional selection and nonempty set of candidate selections.
    The receiver axis is the intersection of the modeled functional receivers.
    A score averages the dimensionless per-receiver means with equal weights
    and requires finite PRS for every off-diagonal pair on that axis, with at
    least one pair per receiver.

    Ranks are descending with equal scores sharing a rank. All configurations
    rank the same cohort, including only sites with matching modeled sources and
    a score in every configuration. Unranked sites retain any available scores
    and their coverage. Rank ranges summarize sensitivity over the supplied
    configurations. The original assessments preserve settings, overlaps and
    other evidence such as supplied ESSA or APOP scores.
    """
    if not assessments or any(
        not isinstance(label, str) or not label.strip() for label in assessments
    ):
        raise ValueError(
            "supply at least one assessment with a nonempty configuration label"
        )
    reference = next(iter(assessments.values()))
    if not reference.sites:
        raise ValueError("site prioritization requires at least one candidate site")
    reference_sites = {site.site_id: site for site in reference.sites}
    indexed = {
        label: _site_index(assessment, reference, reference_sites)
        for label, assessment in assessments.items()
    }
    common_receivers = set.intersection(
        *(
            {receiver.atom_index for receiver in assessment.sites[0].receivers}
            for assessment in assessments.values()
        )
    )
    receiver_atoms = tuple(sorted(common_receivers))
    scores = {
        label: {
            site_id: _normalized_mean(site, receiver_atoms)
            for site_id, site in sites.items()
        }
        for label, sites in indexed.items()
    }
    unranked = {}
    for site_id, site in reference_sites.items():
        sources = set(site.source_atoms)
        if any(values[site_id] is None for values in scores.values()):
            unranked[site_id] = "insufficient_coverage"
        elif any(
            set(sites[site_id].source_atoms) != sources for sites in indexed.values()
        ):
            unranked[site_id] = "different_source_atoms"

    configurations = tuple(
        ConfigurationPriorities(
            label, assessment, _rank_sites(indexed[label], scores[label], unranked)
        )
        for label, assessment in assessments.items()
    )
    ranks = {site_id: [] for site_id in reference_sites if site_id not in unranked}
    for configuration in configurations:
        for priority in configuration.sites:
            if priority.rank is not None:
                ranks[priority.site.site_id].append(priority.rank)
    return SitePrioritization(
        receiver_atoms,
        configurations,
        {site_id: (min(values), max(values)) for site_id, values in ranks.items()},
        unranked,
    )
