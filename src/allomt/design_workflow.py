"""Compose candidate comparison and communication for an allosteric design question."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from math import isfinite

from .communication import (
    CommunicationAnalysis,
    CommunicationModel,
    _EndpointOverlapError,
    compare_communication_routes,
)
from .site_assessment import (
    ReceptorContext,
    SiteScore,
    _atoms,
    _groups,
    _PerturbationResponse,
)
from .site_prioritization import _score_ranks
from .site_regions import SiteRegionComparison, compare_site_regions


@dataclass(frozen=True)
class DesignCandidate:
    """One pocket on the prepared receptor's original atom and group axes."""

    site_id: str
    atoms: tuple[int, ...]
    groups: tuple[int, ...]


@dataclass(frozen=True)
class CandidateCommunication:
    """The communication analysis or coverage outcome for the leading candidate."""

    site_id: str
    status: str
    analysis: CommunicationAnalysis | None = None


@dataclass(frozen=True)
class DesignAnalysis:
    """Candidate selections, comparable scores, rankings and model evidence."""

    receptor: ReceptorContext
    functional_atoms: tuple[int, ...]
    control_regions: dict[str, tuple[int, ...]]
    candidates: tuple[DesignCandidate, ...]
    scores: dict[str, dict[str, float | None]]
    ranks: dict[str, dict[str, int | None]]
    regional: SiteRegionComparison | None
    selected: DesignCandidate | None
    communication: CandidateCommunication | None


def _leading_communication(candidate, model_options, receptor, functional):
    models, graph_backend, max_paths, min_abs_correlation = model_options
    if models is None:
        return CandidateCommunication(candidate.site_id, "not_requested")
    try:
        analysis = compare_communication_routes(
            models,
            reference=receptor,
            site_id=candidate.site_id,
            site_atoms=candidate.atoms,
            functional_atoms=functional,
            graph_backend=graph_backend,
            max_paths=max_paths,
            min_abs_correlation=min_abs_correlation,
        )
    except _EndpointOverlapError:
        return CandidateCommunication(candidate.site_id, "overlapping_endpoints")
    return CandidateCommunication(
        candidate.site_id, "available" if analysis.routes else "no_route", analysis
    )


def analyze_candidate_sites(
    responses: Mapping[str, _PerturbationResponse],
    *,
    receptor: ReceptorContext,
    sites: Mapping[str, Iterable[int]],
    functional_atoms: Iterable[int],
    control_regions: Mapping[str, Iterable[int]],
    geometry_scores: Mapping[str, float | None] | None = None,
    site_scores: Mapping[str, Iterable[SiteScore]] | None = None,
    communication_models: Mapping[str, CommunicationModel] | None = None,
    graph_backend=None,
    max_paths: int = 3,
    min_abs_correlation: float = 0.2,
) -> DesignAnalysis:
    """Compare the same candidates by geometry and functional-region response.

    Use self-normalized ElastNetMT PRS and the original receptor atom indices.
    Supplied geometry scores must have the declared greater-is-better
    orientation. Use None to omit the geometry ranking. The
    mechanical rankings use the minimum functional PRS across settings and
    the minimum functional-minus-control contrast. Each ranking uses complete
    evidence for its own comparison; ties share rank and absent scores stay
    unranked. Regional evidence retains the settings, projections and controls.

    Select a candidate with the best available contrast, using input order for
    ties. With communication inputs and NetworkX, assess its alternative
    residue routes. Its original atom selection and functional assessment can
    be passed to the existing PharmacophoreMT feature handoff. An empty pocket
    set yields an empty analysis, supporting explicit detector misses. Supply
    an empty response mapping to retain geometry when mechanical evidence is unavailable.
    """
    if geometry_scores is not None and set(geometry_scores) - sites.keys():
        raise ValueError("geometry scores must identify declared candidate sites")
    if communication_models is not None and graph_backend is None:
        raise ValueError("communication models require a graph backend")
    size = len(receptor.atom_groups)
    functional = _atoms(functional_atoms, "functional_atoms", size)
    controls = {
        label: _atoms(atoms, f"control {label!r}", size)
        for label, atoms in control_regions.items()
    }
    if not controls or any(
        not isinstance(label, str) or not label.strip() for label in controls
    ):
        raise ValueError("supply at least one labeled control region")
    if any(set(functional).intersection(atoms) for atoms in controls.values()):
        raise ValueError("control regions must be disjoint from the functional atoms")

    candidates = []
    scores = {"geometry": {}} if geometry_scores is not None else {}
    scores.update(functional_prs={}, control_contrast={})
    for site_id, selection in sites.items():
        if not isinstance(site_id, str) or not site_id.strip():
            raise ValueError("candidate site IDs must be nonempty strings")
        atoms = _atoms(selection, f"site {site_id!r}", size)
        groups = tuple(sorted(_groups(atoms, receptor.atom_groups)))
        candidates.append(DesignCandidate(site_id, atoms, groups))
        if geometry_scores is not None:
            value = geometry_scores.get(site_id)
            if value is not None and not isfinite(value):
                raise ValueError("geometry scores must be finite or absent")
            scores["geometry"][site_id] = None if value is None else float(value)
        scores["functional_prs"][site_id] = None
        scores["control_contrast"][site_id] = None

    regional = selected = communication = None
    if candidates and responses:
        by_id = {site.site_id: site for site in candidates}
        regional = compare_site_regions(
            responses,
            receptor=receptor,
            sites={site.site_id: site.atoms for site in candidates},
            functional_atoms=functional,
            control_regions=controls,
            site_scores=site_scores,
        )
        for site in regional.sites:
            has_prs = site.site_id in regional.functional.rank_ranges
            scores["functional_prs"][site.site_id] = (
                min(row.functional_response for row in site.contrasts)
                if has_prs
                else None
            )
            scores["control_contrast"][site.site_id] = (
                site.contrast_range[0] if site.contrast_range is not None else None
            )
        if regional.sites[0].contrast_range is not None:
            selected = by_id[regional.sites[0].site_id]
            model_options = (
                communication_models,
                graph_backend,
                max_paths,
                min_abs_correlation,
            )
            communication = _leading_communication(
                selected, model_options, receptor, functional
            )

    return DesignAnalysis(
        receptor,
        functional,
        controls,
        tuple(candidates),
        scores,
        {method: _score_ranks(values) for method, values in scores.items()},
        regional,
        selected,
        communication,
    )
