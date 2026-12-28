"""Compare multiple allosteric site rankings on a common candidate cohort."""

from collections.abc import Mapping
from dataclasses import dataclass

from ._ackredit import CitedResult, record
from ._references import BORDA
from .site_assessment import _index
from .site_prioritization import _score_ranks


@dataclass(frozen=True)
class SiteRankConsensus(CitedResult):
    """Equal-weight consensus and its complete-case coverage."""

    comparable_ranks: dict[str, dict[str, int]]
    rank_sums: dict[str, int]
    excluded_sites: dict[str, tuple[str, ...]]
    ranks: dict[str, int | None]


def combine_site_ranks(
    rankings: Mapping[str, Mapping[str, int | None]],
) -> SiteRankConsensus:
    """Use the sum of equally weighted ranks on the common scored cohort.

    Supply at least two labeled rankings on the same site IDs. Missing ranks
    stay explicit. Rerank each component within the intersection of available
    candidates before summing ranks, with lower sums preferred and ties
    sharing a rank. The result is an ordering for comparing evidence.
    """
    if len(rankings) < 2 or any(
        not isinstance(method, str) or not method.strip() for method in rankings
    ):
        raise ValueError("supply at least two labeled site rankings")
    sites = tuple(next(iter(rankings.values())))
    site_ids = set(sites)
    if any(values.keys() != site_ids for values in rankings.values()):
        raise ValueError("all rankings must identify the same sites")
    checked = {
        method: {
            site: None if rank is None else _index(rank, "site rank")
            for site, rank in values.items()
        }
        for method, values in rankings.items()
    }
    if any(0 in values.values() for values in checked.values()):
        raise ValueError("site ranks must be positive")
    excluded = {}
    for site in sites:
        missing = tuple(
            method for method, values in checked.items() if values[site] is None
        )
        if missing:
            excluded[site] = missing
    common = tuple(site for site in sites if site not in excluded)
    comparable = {
        method: _score_ranks({site: -values[site] for site in common})
        for method, values in checked.items()
    }
    sums = {
        site: sum(values[site] for values in comparable.values()) for site in common
    }
    ranks = _score_ranks(
        {site: None if site in excluded else -sums[site] for site in sites}
    )
    return SiteRankConsensus(
        comparable,
        sums,
        excluded,
        ranks,
        attribution=record(
            "combine_site_ranks",
            (BORDA, "equal positional steps with local competition ties"),
        ),
    )
