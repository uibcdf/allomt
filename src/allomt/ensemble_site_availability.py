"""Join site availability and allosteric route support on the same frames."""

from collections.abc import Mapping
from dataclasses import dataclass

from .ensemble_routes import (
    ContactSupport,
    EnsembleRouteComparison,
    RouteSupportChange,
    _compare_support,
    _Counts,
)
from .site_assessment import ReceptorContext, _index


@dataclass(frozen=True)
class SiteFrameAvailability:
    """Provider observations of a site on one prepared ensemble's frame axis."""

    receptor: ReceptorContext
    frames: Mapping[int, bool | None]
    provenance: str


@dataclass(frozen=True)
class SiteRouteSupport:
    """Joint availability and conditional route support on the declared weights."""

    receptor: ReceptorContext
    observations: SiteFrameAvailability | None
    site_available: ContactSupport
    route_available: ContactSupport
    simultaneous: ContactSupport
    route_when_site_available: ContactSupport
    route_when_site_unavailable: ContactSupport
    simultaneous_structure_indices: tuple[int, ...]


@dataclass(frozen=True)
class EnsembleSiteRouteComparison:
    """Evidence for a site's simultaneous geometric and allosteric availability."""

    site_id: str
    site_definition: str
    route_family: str
    mask_atom: int | None
    baseline: str | None
    ensembles: dict[str, SiteRouteSupport]
    changes: dict[str, RouteSupportChange]


def _check_observations(observations, ensemble):
    if observations.receptor != ensemble.receptor:
        raise ValueError(
            "site and route observations must use the same prepared ensemble"
        )
    if (
        not isinstance(observations.provenance, str)
        or not observations.provenance.strip()
    ):
        raise ValueError("site availability needs nonempty provenance")
    frames = {}
    for index, available in observations.frames.items():
        index = _index(index, "site structure index")
        if index not in ensemble.frame_weights:
            raise ValueError(
                "site observations must identify frames in the route ensemble"
            )
        if available is not None and not isinstance(available, bool):
            raise ValueError("site availability must be True, False or None")
        frames[index] = available
    return SiteFrameAvailability(ensemble.receptor, frames, observations.provenance)


def _route_support_by_frame(family, paths, mask_atom):
    return {
        index: any(mask_atom not in paths[label] for label in pattern.routes)
        for pattern in family.patterns
        for index in pattern.structure_indices
    }


def _condition_support(ensemble, family, paths, observations, mask_atom):
    site_by_frame = observations.frames if observations else {}
    route_by_frame = _route_support_by_frame(family, paths, mask_atom)
    site, joint = _Counts(), _Counts()
    conditional = {True: _Counts(), False: _Counts()}
    known_site_weight = {True: 0.0, False: 0.0}
    joint_frames = []
    for index, weight in ensemble.frame_weights.items():
        site_available = site_by_frame.get(index)
        route_available = route_by_frame.get(index)
        if site_available is not None:
            site.observe(weight, site_available)
            known_site_weight[site_available] += weight
            if route_available is not None:
                conditional[site_available].observe(weight, route_available)
        if site_available is False or route_available is False:
            joint.observe(weight, False)
        elif site_available is True and route_available is True:
            joint.observe(weight, True)
            joint_frames.append(index)
    routes = family.any_route if mask_atom is None else family.masks[mask_atom].retained
    return SiteRouteSupport(
        ensemble.receptor,
        observations,
        site.summarize(ensemble.total_weight),
        routes,
        joint.summarize(ensemble.total_weight),
        conditional[True].summarize(known_site_weight[True]),
        conditional[False].summarize(known_site_weight[False]),
        tuple(joint_frames),
    )


def compare_ensemble_site_availability(
    comparison: EnsembleRouteComparison,
    *,
    site_id: str,
    site_definition: str,
    route_family: str,
    availability: Mapping[str, SiteFrameAvailability],
    mask_atom: int | None = None,
) -> EnsembleSiteRouteComparison:
    """Measure how often a declared site and at least one of its routes coexist.

    Use frame-specific availability from the same prepared receptor and
    original structure indices as the route analysis. The caller defines
    the availability criterion, labels and provenance. Omitted observations
    and ``None`` values are unknown. A frame supports the joint event when
    both are present. A known absence of either is sufficient to determine
    that the joint event is absent. Other incomplete frames retain bounds.

    Conditional summaries use only frames whose site availability is known
    and equal to the stated condition. All original weights remain in the
    simultaneous comparison. Set ``mask_atom`` to use only routes surviving
    a mask already evaluated for this family. If a baseline was declared,
    compare full-ensemble simultaneous support relative to that baseline.
    """
    for value in (site_id, site_definition):
        if not isinstance(value, str) or not value.strip():
            raise ValueError("declare a site identity and availability definition")
    if route_family not in comparison.route_families:
        raise ValueError("the route family must already be evaluated on the ensembles")
    if availability.keys() - comparison.ensembles.keys():
        raise ValueError("site observations must identify declared route ensembles")
    family = comparison.route_families[route_family]
    if mask_atom is not None:
        mask_atom = _index(mask_atom, "mask atom")
        if mask_atom not in family.definition.mask_atoms:
            raise ValueError("the mask must already be evaluated for the route family")
    observations = {
        label: _check_observations(item, comparison.ensembles[label])
        for label, item in availability.items()
    }
    evidence = {
        label: _condition_support(
            ensemble,
            family.ensembles[label],
            comparison.routes,
            observations.get(label),
            mask_atom,
        )
        for label, ensemble in comparison.ensembles.items()
    }
    baseline = comparison.baseline
    changes = {
        label: _compare_support(row.simultaneous, evidence[baseline].simultaneous)
        for label, row in evidence.items()
        if baseline is not None and label != baseline
    }
    return EnsembleSiteRouteComparison(
        site_id, site_definition, route_family, mask_atom, baseline, evidence, changes
    )
