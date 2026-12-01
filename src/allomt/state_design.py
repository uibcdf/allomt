"""Select allosteric design sites under explicit mechanical objectives."""

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from math import isfinite

from .matched_sites import FunctionalDistances
from .site_prioritization import _score_ranks
from .state_residue_controls import (
    ResidueMatchedStatePriorities,
    prioritize_residue_matched_state_sites,
)
from .state_selectivity import (
    StateResponses,
    StateSitePriorities,
    StateSiteProjection,
    prioritize_state_selective_sites,
)

_SCORES = {
    "preferred_regional_contrast",
    "regional_selectivity",
    "residue_selectivity",
}


@dataclass(frozen=True)
class StateDesignObjective:
    """Strict score bounds, ranking criterion and required PRS configurations."""

    require_above: Mapping[str, float]
    order_by: str
    required_configurations: tuple[str, ...] = ()

    def __post_init__(self):
        bounds = dict(self.require_above)
        if self.order_by not in bounds or bounds.keys() - _SCORES:
            raise ValueError("declare supported score bounds and rank by one of them")
        if any(not isfinite(value) for value in bounds.values()):
            raise ValueError("score bounds must be finite")
        configurations = tuple(self.required_configurations)
        if isinstance(self.required_configurations, str) or any(
            not isinstance(label, str) or not label.strip() for label in configurations
        ):
            raise ValueError("required configuration labels must be nonempty strings")
        if len(set(configurations)) != len(configurations):
            raise ValueError("required configuration labels must be distinct")
        object.__setattr__(self, "require_above", bounds)
        object.__setattr__(self, "required_configurations", configurations)


@dataclass(frozen=True)
class StateDesignSite:
    """Scores, projection and exact preferred-state atom selection of a candidate."""

    site_id: str
    preferred_atoms: tuple[int, ...]
    projection: StateSiteProjection | None
    scores: dict[str, float | None]


@dataclass(frozen=True)
class StateDesignDecision:
    """A site's qualification for one objective and any unmet score criteria."""

    rank: int | None
    status: str
    missing_scores: tuple[str, ...]
    scores_at_or_below_bound: tuple[str, ...]


@dataclass(frozen=True)
class StateDesignShortlist:
    """One objective's ranked selections and retained outcomes for all candidates."""

    objective: StateDesignObjective
    missing_configurations: tuple[str, ...]
    decisions: dict[str, StateDesignDecision]
    preferred_sites: dict[str, tuple[int, ...]]


@dataclass(frozen=True)
class StateDesignPriorities:
    """Matched mechanical observations and selections for several design objectives."""

    regional: StateSitePriorities
    residue_matched: ResidueMatchedStatePriorities
    sites: tuple[StateDesignSite, ...]
    shortlists: dict[str, StateDesignShortlist]


def _shortlist(objective, sites, configurations):
    missing_configs = tuple(
        label
        for label in objective.required_configurations
        if label not in configurations
    )
    reasons = {}
    eligible = {}
    for site in sites:
        missing, below = [], []
        for name, bound in objective.require_above.items():
            value = site.scores[name]
            if value is None:
                missing.append(name)
            elif value <= bound:
                below.append(name)
        if missing_configs:
            status = "missing_configurations"
        elif missing:
            status = "missing_scores"
        elif below:
            status = "below_or_at_bound"
        else:
            status = "eligible"
            eligible[site.site_id] = site.scores[objective.order_by]
        reasons[site.site_id] = status, tuple(missing), tuple(below)

    ranks = _score_ranks(eligible)
    selections = {site.site_id: site.preferred_atoms for site in sites}
    return StateDesignShortlist(
        objective,
        missing_configs,
        {
            label: StateDesignDecision(ranks.get(label), *reason)
            for label, reason in reasons.items()
        },
        {label: selections[label] for label in ranks},
    )


def prioritize_state_design_sites(
    states: Mapping[str, StateResponses],
    *,
    preferred_state: str,
    sites: Mapping[str, Iterable[int]],
    functional_atoms: Iterable[int],
    control_regions: Mapping[str, Iterable[int]],
    geometry: Mapping[str, FunctionalDistances],
    distance_tolerance: object,
    get_value: Callable[..., object],
    objectives: Mapping[str, StateDesignObjective],
    minimum_controls: int = 3,
    minimum_site_group_coverage: float = 1.0,
    record_source_contrasts: bool = False,
) -> StateDesignPriorities:
    """Make separate design shortlists from the same matched response evidence.

    The input contract combines the regional and paired-residue state
    comparisons. Both score the same shared site groups and functional
    receivers. Define each objective with strict lower bounds on one or more
    dimensionless scores. ``preferred_regional_contrast`` is the smallest
    functional-minus-control response in the preferred state.
    ``regional_selectivity`` is the smallest preferred-minus-alternative
    change in that contrast. ``residue_selectivity`` is the smallest excess
    change over paired residue controls. Use the chosen score for ranking,
    with larger values preferred and ties sharing a rank.

    A site qualifies only when every required score exceeds its bound and
    all requested configuration labels are shared by every state. Keep the
    two analyses, all observed scores and each exclusion reason. Enable
    ``record_source_contrasts`` to retain paired contributions by residue. Eligible
    selections on the original receptor can be passed to ``assess_sites``.
    """
    if not objectives or any(
        not isinstance(label, str) or not label.strip() for label in objectives
    ):
        raise ValueError("supply at least one objective with a nonempty label")
    selections = {label: tuple(atoms) for label, atoms in sites.items()}
    functional = tuple(functional_atoms)
    matched = prioritize_residue_matched_state_sites(
        states,
        preferred_state=preferred_state,
        sites=selections,
        functional_atoms=functional,
        geometry=geometry,
        distance_tolerance=distance_tolerance,
        get_value=get_value,
        minimum_controls=minimum_controls,
        minimum_site_group_coverage=minimum_site_group_coverage,
        record_source_contrasts=record_source_contrasts,
    )
    regional = prioritize_state_selective_sites(
        states,
        preferred_state=preferred_state,
        sites=selections,
        functional_atoms=functional,
        control_regions=control_regions,
        minimum_site_group_coverage=minimum_site_group_coverage,
    )
    preferred = regional.regions.get(preferred_state)
    local_scores = (
        {
            row.site_id: row.contrast_range[0]
            for row in preferred.sites
            if row.contrast_range is not None
        }
        if preferred is not None
        else {}
    )
    regional_scores = {site.site_id: site.score for site in regional.sites}
    evidence = tuple(
        StateDesignSite(
            site.site_id,
            site.preferred_atoms,
            site.projection,
            {
                "preferred_regional_contrast": local_scores.get(site.site_id),
                "regional_selectivity": regional_scores[site.site_id],
                "residue_selectivity": site.score,
            },
        )
        for site in matched.sites
    )
    configurations = set(regional.common_configurations)
    return StateDesignPriorities(
        regional,
        matched,
        evidence,
        {
            label: _shortlist(objective, evidence, configurations)
            for label, objective in objectives.items()
        },
    )
