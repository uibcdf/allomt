"""Prioritize fixed intervention sites by a paired response across receptor states."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field

from .site_assessment import ReceptorContext, _atoms, _groups, _PerturbationResponse
from .site_comparison import _check_model_settings
from .site_prioritization import _score_ranks
from .site_regions import SiteRegionComparison, compare_site_regions


@dataclass(frozen=True)
class StateResponses:
    """One prepared state, with PRS configurations and its atom correspondence."""

    receptor: ReceptorContext
    responses: Mapping[str, _PerturbationResponse]
    atom_map: Mapping[int, int] | None = None


@dataclass(frozen=True)
class StateContrastChange:
    """Preferred-minus-alternative functional contrasts for one configuration."""

    alternative_state: str
    configuration: str
    preferred_contrasts: dict[str, float | None]
    alternative_contrasts: dict[str, float | None]
    differences: dict[str, float | None]


@dataclass(frozen=True)
class StateSelectiveSite:
    """Mapped site selections, coverage and their conservative selectivity score."""

    site_id: str
    state_atoms: dict[str, tuple[int, ...]]
    missing_preferred_atoms: dict[str, tuple[int, ...]]
    changes: tuple[StateContrastChange, ...]
    score: float | None
    status: str


@dataclass(frozen=True)
class StateSiteProjection:
    """Original residue groups and the common modeled sources used to score a site."""

    preferred_groups: tuple[int, ...]
    shared_preferred_groups: tuple[int, ...]
    coverage: float
    state_sources: dict[str, tuple[int, ...]]


@dataclass(frozen=True)
class StateSitePriorities:
    """State selectivity and regional assessments on the compared axes."""

    preferred_state: str
    receptors: dict[str, ReceptorContext]
    alternative_atom_maps: dict[str, dict[int, int]]
    common_configurations: tuple[str, ...]
    missing_configurations: dict[str, tuple[str, ...]]
    regions: dict[str, SiteRegionComparison]
    sites: tuple[StateSelectiveSite, ...]
    ranks: dict[str, int | None]
    score_unit: str = "dimensionless"
    minimum_site_group_coverage: float | None = None
    site_projections: dict[str, StateSiteProjection] = field(default_factory=dict)


def _labeled_atoms(selections, size, name):
    if any(not isinstance(label, str) or not label.strip() for label in selections):
        raise ValueError(f"{name} labels must be nonempty strings")
    return {
        label: _atoms(atoms, f"{name} {label!r}", size)
        for label, atoms in selections.items()
    }


def _state_mapping(preferred, state):
    if state.atom_map is None:
        raise ValueError(
            "each alternative state requires a preferred-to-member atom map"
        )
    left, right = preferred.atom_groups, state.receptor.atom_groups
    sources = _atoms(state.atom_map, "preferred atom map", len(left))
    targets = _atoms(state.atom_map.values(), "alternative atom map", len(right))
    mapping = dict(zip(sources, targets, strict=True))
    group_mapping, inverse = {}, {}
    for source, target in mapping.items():
        first, second = left[source], right[target]
        if first is not None and second is not None:
            if (
                group_mapping.setdefault(first, second) != second
                or inverse.setdefault(second, first) != first
            ):
                raise ValueError("mapped assigned groups must correspond one-to-one")
    return mapping


def _check_paired_axes(reference, member, atom_map, required):
    _check_model_settings(reference, member)
    required = required | set(reference.source_atoms) | set(reference.receiver_atoms)
    if required - atom_map.keys():
        raise ValueError(
            "alternative atom maps must cover the compared PRS axes and endpoints"
        )
    for axis in ("source_atoms", "receiver_atoms"):
        if {atom_map[atom] for atom in getattr(reference, axis)} != set(
            getattr(member, axis)
        ):
            raise ValueError(
                "compared PRS source and receiver populations must match after mapping"
            )


def _preferred_response(states, preferred_state):
    if (
        preferred_state not in states
        or len(states) < 2
        or any(not isinstance(label, str) or not label.strip() for label in states)
    ):
        raise ValueError("supply a named preferred state and at least one alternative")
    preferred = states[preferred_state]
    if preferred.atom_map is not None:
        raise ValueError("the preferred state uses its original atom indices")
    return preferred


def _paired_states(states, preferred_state, endpoints):
    preferred = states[preferred_state]
    available = tuple(
        dict.fromkeys(config for state in states.values() for config in state.responses)
    )
    if any(not isinstance(label, str) or not label.strip() for label in available):
        raise ValueError("configuration labels must be nonempty strings")
    common = tuple(
        config
        for config in preferred.responses
        if all(config in state.responses for state in states.values())
    )
    missing = {
        label: tuple(config for config in available if config not in state.responses)
        for label, state in states.items()
    }

    maps = {
        label: {atom: atom for atom in range(len(preferred.receptor.atom_groups))}
        if label == preferred_state
        else _state_mapping(preferred.receptor, state)
        for label, state in states.items()
    }
    for label, mapping in maps.items():
        if endpoints - mapping.keys():
            raise ValueError(
                "alternative atom maps must cover the functional and control selections"
            )
        for config in common:
            _check_paired_axes(
                preferred.responses[config],
                states[label].responses[config],
                mapping,
                endpoints,
            )
    return common, missing, maps


def _shared_source_atoms(preferred, common):
    size = len(preferred.receptor.atom_groups)
    return set.intersection(
        *(
            set(_atoms(preferred.responses[config].source_atoms, "PRS sources", size))
            for config in common
        )
    )


def _project_site_groups(candidates, states, preferred, common, maps):
    groups = preferred.receptor.atom_groups
    by_group = {}
    for atom in sorted(_shared_source_atoms(preferred, common)):
        if groups[atom] is not None and all(
            state.receptor.atom_groups[maps[label][atom]] is not None
            for label, state in states.items()
        ):
            by_group.setdefault(groups[atom], []).append(atom)

    projections = {}
    for site, atoms in candidates.items():
        if any(groups[atom] is None for atom in atoms):
            raise ValueError(f"site {site!r} needs an assigned group for each atom")
        original = tuple(sorted(_groups(atoms, groups)))
        shared = tuple(group for group in original if group in by_group)
        if any(len(by_group[group]) != 1 for group in shared):
            raise ValueError(
                f"site {site!r} needs exactly one shared modeled source per group"
            )
        sources = tuple(by_group[group][0] for group in shared)
        projections[site] = StateSiteProjection(
            original,
            shared,
            len(shared) / len(original),
            {
                label: tuple(mapping[atom] for atom in sources)
                for label, mapping in maps.items()
            },
        )
    return projections


def _projected_sites(region):
    return {
        config.label: {
            site.site_id: site.source_atoms for site in config.assessment.sites
        }
        for config in region.functional.configurations
    }


def _compare_projections(regions, preferred, maps):
    reference = regions[preferred]
    functional = reference.functional.receiver_atoms
    controls = {
        label: value.receiver_atoms for label, value in reference.controls.items()
    }
    sources = _projected_sites(reference)
    changed = set()
    for label, current in regions.items():
        mapping = maps[label]
        if {mapping[atom] for atom in functional} != set(
            current.functional.receiver_atoms
        ):
            raise ValueError(
                "state selectivity requires matching modeled functional receivers"
            )
        for control, atoms in controls.items():
            if {mapping[atom] for atom in atoms} != set(
                current.controls[control].receiver_atoms
            ):
                raise ValueError(
                    "state selectivity requires matching modeled control receivers"
                )
        for config, sites in _projected_sites(current).items():
            changed.update(
                site
                for site, atoms in sites.items()
                if {mapping[atom] for atom in sources[config][site]} != set(atoms)
            )
    return changed


def _changes(site, reference, alternatives):
    preferred_rows = reference[site].contrasts
    return tuple(
        StateContrastChange(
            label,
            left.configuration,
            left.differences,
            right.differences,
            {
                control: value - right.differences[control]
                if value is not None and right.differences[control] is not None
                else None
                for control, value in left.differences.items()
            },
        )
        for label, sites in alternatives.items()
        for left, right in zip(preferred_rows, sites[site].contrasts, strict=True)
    )


def prioritize_state_selective_sites(
    states: Mapping[str, StateResponses],
    *,
    preferred_state: str,
    sites: Mapping[str, Iterable[int]],
    functional_atoms: Iterable[int],
    control_regions: Mapping[str, Iterable[int]],
    minimum_site_group_coverage: float | None = None,
) -> StateSitePriorities:
    """Rank sites by the smallest preferred-minus-alternative regional contrast.

    Define sites, functional atoms and controls on the preferred receptor.
    Supply one-to-one preferred-to-member atom maps for the alternatives.
    Compare only configuration labels shared by every state, with matching
    self-normalized PRS model settings and source and receiver populations
    after mapping. Record absent configurations and site atoms explicitly.
    By default, ranking requires a complete atom map for each original site.
    Supply a coverage floor in [0, 1] to compare sites by shared modeled
    residue groups. Each retained group must have a single common modeled
    source across states and settings. Coverage uses all original site groups
    as the denominator, and scoring requires at least one shared group.

    Subtract each control response from the functional response within each
    state. Compare these contrasts on matched sites, receivers and settings.
    The score is the smallest difference across alternative states, controls
    and configurations, with larger values preferred. It requires complete
    finite observations on the compared axes. Regional assessments contain
    the atoms used for scoring. The per-site records keep the original
    preferred selection, mapped alternative atoms and all mapping gaps.
    """
    preferred = _preferred_response(states, preferred_state)
    if (
        minimum_site_group_coverage is not None
        and not 0 <= minimum_site_group_coverage <= 1
    ):
        raise ValueError("minimum site group coverage must be in [0, 1]")
    size = len(preferred.receptor.atom_groups)
    candidates = _labeled_atoms(sites, size, "site")
    functional = _atoms(functional_atoms, "functional atoms", size)
    functional_groups = _groups(functional, preferred.receptor.atom_groups)
    controls = _labeled_atoms(control_regions, size, "control region")
    if not controls:
        raise ValueError("supply at least one control region")
    if any(
        set(functional).intersection(atoms)
        or functional_groups & _groups(atoms, preferred.receptor.atom_groups)
        for atoms in controls.values()
    ):
        raise ValueError(
            "control regions must be disjoint from the functional selection"
        )
    endpoints = set(functional).union(*controls.values())

    common, missing, maps = _paired_states(states, preferred_state, endpoints)

    site_gaps = {
        site: {
            label: tuple(atom for atom in atoms if atom not in mapping)
            for label, mapping in maps.items()
        }
        for site, atoms in candidates.items()
    }
    projections = {}
    if minimum_site_group_coverage is None:
        covered = {
            site: atoms
            for site, atoms in candidates.items()
            if not any(site_gaps[site].values())
        }
    else:
        if common:
            projections = _project_site_groups(
                candidates, states, preferred, common, maps
            )
        covered = {
            site: projection.state_sources[preferred_state]
            for site, projection in projections.items()
            if projection.shared_preferred_groups
            and projection.coverage >= minimum_site_group_coverage
        }
    regions = {}
    if common and covered:
        for label, state in states.items():
            mapping = maps[label]
            regions[label] = compare_site_regions(
                {config: state.responses[config] for config in common},
                receptor=state.receptor,
                sites={
                    site: tuple(mapping[atom] for atom in atoms)
                    for site, atoms in covered.items()
                },
                functional_atoms=tuple(mapping[atom] for atom in functional),
                control_regions={
                    control: tuple(mapping[atom] for atom in atoms)
                    for control, atoms in controls.items()
                },
            )
    changed = _compare_projections(regions, preferred_state, maps) if regions else set()
    indexed = {
        label: {row.site_id: row for row in region.sites}
        for label, region in regions.items()
    }
    alternatives = {
        label: rows for label, rows in indexed.items() if label != preferred_state
    }

    evidence = []
    for site, atoms in candidates.items():
        changes, score = (), None
        if minimum_site_group_coverage is None and site not in covered:
            status = "unmapped_site_atoms"
        elif not common:
            status = "no_common_configurations"
        elif site not in covered:
            status = "insufficient_shared_site_groups"
        elif site in changed:
            status = "different_modeled_sources"
        else:
            changes = _changes(site, indexed[preferred_state], alternatives)
            status = "insufficient_prs_coverage"
            if all(rows[site].contrast_range is not None for rows in indexed.values()):
                score = min(
                    value for row in changes for value in row.differences.values()
                )
                status = "ranked"
        evidence.append(
            StateSelectiveSite(
                site,
                {
                    label: tuple(mapping[atom] for atom in atoms if atom in mapping)
                    for label, mapping in maps.items()
                },
                site_gaps[site],
                changes,
                score,
                status,
            )
        )
    return StateSitePriorities(
        preferred_state,
        {label: state.receptor for label, state in states.items()},
        {label: mapping for label, mapping in maps.items() if label != preferred_state},
        common,
        missing,
        regions,
        tuple(evidence),
        _score_ranks({row.site_id: row.score for row in evidence}),
        minimum_site_group_coverage=minimum_site_group_coverage,
        site_projections=projections,
    )
