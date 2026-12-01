"""Measure site-specific mechanical differences with paired residue controls."""

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from math import isfinite
from statistics import fmean, median

from .design_workflow import DesignCandidate
from .matched_sites import FunctionalDistances, _nearest_distances
from .residue_matched_sites import _response_axes, _source_means
from .site_assessment import ReceptorContext, _atoms, _groups, _index
from .site_prioritization import _score_ranks
from .state_selectivity import (
    StateResponses,
    StateSiteProjection,
    _labeled_atoms,
    _paired_states,
    _preferred_response,
    _project_site_groups,
    _shared_source_atoms,
)


@dataclass(frozen=True)
class StateResidueContrast:
    """Dimensionless preferred-minus-alternative changes for one configuration."""

    alternative_state: str
    configuration: str
    site_change: float
    control_change: float
    excess_change: float


@dataclass(frozen=True)
class ResidueSourceContrast:
    """The paired change of one source and the median change of its controls."""

    preferred_atom: int
    site_change: float
    control_change: float


@dataclass(frozen=True)
class StateResidueSourceContrasts:
    """Source-level observations for a matched state and configuration pair."""

    alternative_state: str
    configuration: str
    sources: tuple[ResidueSourceContrast, ...]


@dataclass(frozen=True)
class ResidueMatchedStateSite:
    """Original site, common group coverage and its paired residue comparisons."""

    site_id: str
    preferred_atoms: tuple[int, ...]
    projection: StateSiteProjection | None
    control_sets: dict[int, tuple[int, ...]]
    contrasts: tuple[StateResidueContrast, ...]
    score: float | None
    status: str


@dataclass(frozen=True)
class ResidueMatchedStatePriorities:
    """State contrasts with nearest distances and controls on the preferred axis."""

    preferred_state: str
    receptors: dict[str, ReceptorContext]
    alternative_atom_maps: dict[str, dict[int, int]]
    functional_receivers: dict[str, tuple[int, ...]]
    common_configurations: tuple[str, ...]
    missing_configurations: dict[str, tuple[str, ...]]
    nearest_distances_nm: dict[str, dict[int, float]]
    distance_provenance: dict[str, str]
    control_pool: tuple[int, ...]
    distance_tolerance_nm: float
    minimum_controls: int
    minimum_site_group_coverage: float
    sites: tuple[ResidueMatchedStateSite, ...]
    ranks: dict[str, int | None]
    score_unit: str = "dimensionless"
    source_contrasts: dict[str, tuple[StateResidueSourceContrasts, ...]] = field(
        default_factory=dict
    )


def _paired_observations(
    states, preferred, common, maps, functional, geometry, get_value
):
    distances, means = {}, {}
    shared_sources = sorted(_shared_source_atoms(states[preferred], common))
    for label, state in states.items():
        members = maps[label]
        receptor = state.receptor
        receivers = functional[label]
        groups = _groups(receivers, receptor.atom_groups)
        if len(groups) != len(receivers):
            raise ValueError("functional receivers must identify one atom per residue")
        native_distances = _nearest_distances(
            geometry[label], receptor, receivers, get_value
        )
        distances[label] = {
            atom: native_distances[members[atom]]
            for atom in shared_sources
            if members[atom] in native_distances
        }
        exclusion = DesignCandidate(
            "functional region", receivers, tuple(sorted(groups))
        )
        for config in common:
            response = state.responses[config]
            sources, columns = _response_axes(response, receptor, receivers)
            if columns.keys() != set(receivers):
                raise ValueError(
                    "functional receivers must appear on every compared PRS receiver axis"
                )
            native_means = _source_means(
                response.matrix,
                sources,
                tuple(columns[atom] for atom in receivers),
                exclusion,
                receptor.atom_groups,
            )
            means[label, config] = {
                atom: native_means[members[atom]]
                for atom in shared_sources
                if members[atom] in native_means
            }
    deltas = {
        (label, config): {
            atom: means[preferred, config][atom] - means[label, config][atom]
            for atom in means[preferred, config].keys() & means[label, config].keys()
        }
        for label in states
        if label != preferred
        for config in common
    }
    return distances, deltas


def _site_contrasts(
    sources,
    site_groups,
    atom_groups,
    distances,
    pool,
    deltas,
    tolerance,
    minimum,
    record_source_contrasts,
):
    if any(set(sources) - values.keys() for values in distances.values()):
        return {}, (), (), "missing_distances"
    eligible = tuple(atom for atom in pool if atom_groups[atom] not in site_groups)
    controls = {
        source: tuple(
            atom
            for atom in eligible
            if all(
                abs(values[source] - values[atom]) <= tolerance
                for values in distances.values()
            )
        )
        for source in sources
    }
    if any(len(atoms) < minimum for atoms in controls.values()):
        return controls, (), (), "insufficient_controls"
    required = set(sources).union(*controls.values())
    if any(required - changes.keys() for changes in deltas.values()):
        return controls, (), (), "insufficient_prs_coverage"

    rows, detail = [], []
    for (label, config), changes in deltas.items():
        site_changes = tuple(changes[source] for source in sources)
        control_changes = tuple(
            median(changes[atom] for atom in atoms) for atoms in controls.values()
        )
        observed, expected = fmean(site_changes), fmean(control_changes)
        rows.append(
            StateResidueContrast(label, config, observed, expected, observed - expected)
        )
        if record_source_contrasts:
            detail.append(
                StateResidueSourceContrasts(
                    label,
                    config,
                    tuple(
                        ResidueSourceContrast(atom, site_change, control_change)
                        for atom, site_change, control_change in zip(
                            sources, site_changes, control_changes, strict=True
                        )
                    ),
                )
            )
    return controls, tuple(rows), tuple(detail), "ranked"


def prioritize_residue_matched_state_sites(
    states: Mapping[str, StateResponses],
    *,
    preferred_state: str,
    sites: Mapping[str, Iterable[int]],
    functional_atoms: Iterable[int],
    geometry: Mapping[str, FunctionalDistances],
    distance_tolerance: object,
    get_value: Callable[..., object],
    minimum_controls: int = 3,
    minimum_site_group_coverage: float = 1.0,
    record_source_contrasts: bool = False,
) -> ResidueMatchedStatePriorities:
    """Rank the excess preferred-minus-alternative response of a site.

    Supply paired normalized PRS with one source per modeled residue. Specify
    exact modeled functional receivers on the preferred receptor and distance
    matrices to their mapped equivalents for each state. Compare one shared
    modeled source per retained site group and keep the original site selection.

    For each site source use the same matched control residues in all states
    and settings. A control matches when its nearest-functional distance is
    within the tolerance of the site source in every state. Exclude all
    original site and functional groups from the pool for that site. Each
    source must meet the control count and all used PRS values must be finite.

    For each comparison average the paired changes at the site, then subtract
    the average of the per-source medians of paired control changes. Rank by
    the smallest excess across shared configurations and alternative states.
    Control IDs and nearest distances use the preferred atom axis. Distances
    are extracted in nm and contrast scores are dimensionless. Enable
    ``record_source_contrasts`` to retain each ranked site's source changes
    and matched control medians for residue-level sensitivity analysis.
    """
    preferred = _preferred_response(states, preferred_state)
    if geometry.keys() != states.keys():
        raise ValueError("supply distance geometry for every compared state")
    minimum = _index(minimum_controls, "minimum_controls")
    tolerance = float(get_value(distance_tolerance, to_unit="nm"))
    if not minimum or not isfinite(tolerance) or tolerance < 0:
        raise ValueError(
            "supply a finite nonnegative distance and positive control count"
        )
    if not 0 <= minimum_site_group_coverage <= 1:
        raise ValueError("minimum site group coverage must be in [0, 1]")

    groups = preferred.receptor.atom_groups
    candidates = _labeled_atoms(sites, len(groups), "site")
    functional = _atoms(functional_atoms, "functional atoms", len(groups))
    functional_groups = _groups(functional, groups)
    common, missing, maps = _paired_states(states, preferred_state, set(functional))
    receivers = {
        label: tuple(mapping[atom] for atom in functional)
        for label, mapping in maps.items()
    }
    projections, distances, deltas, pool = {}, {}, {}, ()
    if common:
        projections = _project_site_groups(candidates, states, preferred, common, maps)
        distances, deltas = _paired_observations(
            states, preferred_state, common, maps, receivers, geometry, get_value
        )
        pool = tuple(
            sorted(
                atom
                for atom in set.intersection(
                    *(set(values) for values in distances.values())
                )
                if groups[atom] not in functional_groups
            )
        )

    evidence, source_contrasts = [], {}
    for label, atoms in candidates.items():
        projection = projections.get(label)
        controls, rows = {}, ()
        if projection is None:
            status = "no_common_configurations"
        elif functional_groups.intersection(projection.preferred_groups):
            status = "overlaps_functional_region"
        elif (
            not projection.shared_preferred_groups
            or projection.coverage < minimum_site_group_coverage
        ):
            status = "insufficient_shared_site_groups"
        else:
            controls, rows, detail, status = _site_contrasts(
                projection.state_sources[preferred_state],
                set(projection.preferred_groups),
                groups,
                distances,
                pool,
                deltas,
                tolerance,
                minimum,
                record_source_contrasts,
            )
            if detail:
                source_contrasts[label] = detail
        evidence.append(
            ResidueMatchedStateSite(
                label,
                atoms,
                projection,
                controls,
                rows,
                min((row.excess_change for row in rows), default=None),
                status,
            )
        )
    return ResidueMatchedStatePriorities(
        preferred_state,
        {label: state.receptor for label, state in states.items()},
        {label: mapping for label, mapping in maps.items() if label != preferred_state},
        receivers,
        common,
        missing,
        distances,
        {label: item.provenance for label, item in geometry.items()},
        pool,
        tolerance,
        minimum,
        minimum_site_group_coverage,
        tuple(evidence),
        _score_ranks({site.site_id: site.score for site in evidence}),
        source_contrasts=source_contrasts,
    )
