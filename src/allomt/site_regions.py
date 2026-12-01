"""Compare the response of a functional region with declared control regions."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass

from .site_assessment import (
    ReceptorContext,
    SiteScore,
    _PerturbationResponse,
    assess_sites,
)
from .site_prioritization import SitePrioritization, prioritize_sites


@dataclass(frozen=True)
class RegionContrast:
    """Functional-minus-control normalized PRS for one site and configuration."""

    configuration: str
    functional_response: float | None
    control_responses: dict[str, float | None]
    differences: dict[str, float | None]


@dataclass(frozen=True)
class SiteRegionEvidence:
    """One site's observed contrasts and range across all declared comparisons."""

    site_id: str
    site_atoms: tuple[int, ...]
    contrasts: tuple[RegionContrast, ...]
    contrast_range: tuple[float, float] | None


@dataclass(frozen=True)
class SiteRegionComparison:
    """Regional PRS profiles and comparison with declared controls."""

    functional: SitePrioritization
    controls: dict[str, SitePrioritization]
    sites: tuple[SiteRegionEvidence, ...]


def _region_scores(priorities):
    return {
        (configuration.label, entry.site.site_id): entry.mean_normalized_prs
        for configuration in priorities.configurations
        for entry in configuration.sites
    }


def _contrast(configuration, site_id, functional_scores, control_scores):
    key = (configuration, site_id)
    functional = functional_scores[key]
    controls = {label: values[key] for label, values in control_scores.items()}
    differences = {
        label: functional - control
        if functional is not None and control is not None
        else None
        for label, control in controls.items()
    }
    return RegionContrast(configuration, functional, controls, differences)


def compare_site_regions(
    responses: Mapping[str, _PerturbationResponse],
    *,
    receptor: ReceptorContext,
    sites: Mapping[str, Iterable[int]],
    functional_atoms: Iterable[int],
    control_regions: Mapping[str, Iterable[int]],
    site_scores: Mapping[str, Iterable[SiteScore]] | None = None,
) -> SiteRegionComparison:
    """Compare site-to-region response with explicitly chosen controls.

    Supply labeled, self-normalized ElastNetMT PRS responses for the same
    prepared receptor. The functional and control selections use original
    receptor atom indices. Choose each control to suit the scientific question.
    A control must be disjoint from the functional selection and its common
    modeled receivers. Each region uses its own common modeled receiver set
    and equal receiver weights, as in ``prioritize_sites``.

    Differences are dimensionless means for the functional region minus each
    control, calculated within a configuration. A contrast range requires
    complete finite off-diagonal coverage on the compared axes and matching
    modeled sources across settings. Sites with a range are ordered by their
    smallest difference across controls and settings, descending. Sites with
    incomplete evidence keep their per-configuration values and appear last.
    All regional assessments preserve projection, overlap and provider settings.
    """
    if not control_regions or any(
        not isinstance(label, str) or not label.strip() for label in control_regions
    ):
        raise ValueError("supply at least one control region with a nonempty label")
    functional_atoms = tuple(functional_atoms)
    sites = {label: tuple(atoms) for label, atoms in sites.items()}
    if site_scores is not None:
        site_scores = {label: tuple(scores) for label, scores in site_scores.items()}

    def prioritize(atoms):
        return prioritize_sites(
            {
                label: assess_sites(
                    response,
                    receptor=receptor,
                    sites=sites,
                    functional_atoms=atoms,
                    site_scores=site_scores,
                )
                for label, response in responses.items()
            }
        )

    functional = prioritize(functional_atoms)
    controls = {}
    for label, atoms in control_regions.items():
        atoms = tuple(atoms)
        control = prioritize(atoms)
        if set(functional_atoms).intersection(atoms) or set(
            functional.receiver_atoms
        ).intersection(control.receiver_atoms):
            raise ValueError(f"control region {label!r} overlaps the functional region")
        controls[label] = control

    comparable = functional.rank_ranges.keys() & set.intersection(
        *(set(control.rank_ranges) for control in controls.values())
    )
    functional_scores = _region_scores(functional)
    control_scores = {
        label: _region_scores(control) for label, control in controls.items()
    }
    ranked = []
    incomplete = []
    for site_id, atoms in sites.items():
        contrasts = tuple(
            _contrast(label, site_id, functional_scores, control_scores)
            for label in responses
        )
        if site_id in comparable:
            values = [value for row in contrasts for value in row.differences.values()]
            ranked.append(
                SiteRegionEvidence(
                    site_id, atoms, contrasts, (min(values), max(values))
                )
            )
        else:
            incomplete.append(SiteRegionEvidence(site_id, atoms, contrasts, None))
    ranked.sort(key=lambda entry: entry.contrast_range[0], reverse=True)
    return SiteRegionComparison(functional, controls, tuple(ranked + incomplete))
