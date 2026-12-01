"""Prioritize distal candidates against geometrically matched pocket controls."""

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from math import isfinite
from statistics import fmean, median

from .communication import CommunicationModel
from .design_workflow import (
    CandidateCommunication,
    DesignAnalysis,
    DesignCandidate,
    _leading_communication,
)
from .site_assessment import ReceptorContext, _atoms, _groups, _index
from .site_prioritization import _score_ranks


@dataclass(frozen=True)
class FunctionalDistances:
    """Provider length matrix on original source and functional atom axes."""

    receptor: ReceptorContext
    source_atoms: Iterable[int]
    functional_atoms: Iterable[int]
    lengths: object
    provenance: str


@dataclass(frozen=True)
class MatchedPocketResponse:
    """Functional mean normalized PRS relative to the same controls in one model."""

    configuration: str
    functional_prs: float
    control_median_prs: float
    excess_prs: float


@dataclass(frozen=True)
class MatchedPocket:
    """Distal eligibility, matched controls and comparative evidence for one pocket."""

    site: DesignCandidate
    modeled_sources: tuple[int, ...]
    mean_nearest_distance: float | None
    controls: tuple[str, ...]
    responses: tuple[MatchedPocketResponse, ...]
    score: float | None
    status: str


@dataclass(frozen=True)
class DistalSitePriorities:
    """Distal rankings and one candidate for mechanism and design follow-up."""

    pockets: tuple[MatchedPocket, ...]
    ranks: dict[str, dict[str, int | None]]
    selected: DesignCandidate | None
    selection_method: str | None
    communication: CandidateCommunication | None
    functional_receivers: tuple[int, ...]
    max_size_ratio: float
    distance_tolerance: float
    distance_unit: str
    minimum_controls: int
    distance_provenance: str | None


def _nearest_distances(geometry, receptor, receivers, get_value):
    if geometry.receptor != receptor:
        raise ValueError(
            "distance and PRS comparisons must use the same prepared receptor"
        )
    if not isinstance(geometry.provenance, str) or not geometry.provenance.strip():
        raise ValueError("distance provenance must be a nonempty string")
    size = len(receptor.atom_groups)
    sources = _atoms(geometry.source_atoms, "distance source atoms", size)
    functional = _atoms(geometry.functional_atoms, "distance functional atoms", size)
    if set(functional) != set(receivers):
        raise ValueError(
            "distance receivers must match the common functional PRS receivers"
        )
    matrix = tuple(
        tuple(map(float, row)) for row in get_value(geometry.lengths, to_unit="nm")
    )
    if len(matrix) != len(sources) or any(
        len(row) != len(functional)
        or any(not isfinite(value) or value < 0 for value in row)
        for row in matrix
    ):
        raise ValueError("supply finite nonnegative distances on the declared axes")
    return {atom: min(row) for atom, row in zip(sources, matrix, strict=True)}


def _disjoint(first, second):
    return not (
        set(first.atoms).intersection(second.atoms)
        or set(first.groups).intersection(second.groups)
    )


def _matched_responses(candidate, controls, contrasts):
    responses = []
    for index, row in enumerate(contrasts[candidate]):
        control_median = median(
            contrasts[label][index].functional_response for label in controls
        )
        responses.append(
            MatchedPocketResponse(
                row.configuration,
                row.functional_response,
                control_median,
                row.functional_response - control_median,
            )
        )
    return tuple(responses)


def prioritize_matched_sites(
    analysis: DesignAnalysis,
    *,
    geometry: FunctionalDistances | None,
    distance_tolerance: object,
    get_value: Callable[..., object],
    max_size_ratio: float = 1.5,
    minimum_controls: int = 3,
    communication_models: Mapping[str, CommunicationModel] | None = None,
    graph_backend=None,
    max_paths: int = 3,
    min_abs_correlation: float = 0.2,
) -> DistalSitePriorities:
    """Compare distal pockets with other pockets of similar modeled size and distance.

    Require disjoint atom and residue-group selections for both the functional
    region and each candidate-control pair. Geometry must identify the same
    prepared receptor and common functional PRS receivers. Supply length
    quantities and pass ``pyunitwizard.get_value`` for extraction in nm.

    Match modeled source count by the ratio of larger to smaller and mean
    nearest-receiver distance by the absolute tolerance. Reuse the same
    controls across configurations. Only candidates with comparable PRS
    profiles can act as controls. Controls are detected pockets of unknown
    functional status. The score is the smallest candidate-minus-control-median
    PRS excess across configurations, with a declared minimum cohort size.

    Preserve the full input analysis and compare two new ranks. Distal PRS is
    also available for disjoint pockets without enough matched controls. Prefer
    the leading matched contrast for follow-up, or the leading distal PRS when
    matched scores are unavailable. The outcome records that choice.
    """
    count = _index(minimum_controls, "minimum_controls")
    tolerance = float(get_value(distance_tolerance, to_unit="nm"))
    if not count or not isfinite(max_size_ratio) or max_size_ratio < 1.0:
        raise ValueError(
            "minimum_controls must be positive and max_size_ratio at least one"
        )
    if not isfinite(tolerance) or tolerance < 0:
        raise ValueError("distance_tolerance must be a finite nonnegative length")
    if communication_models is not None and graph_backend is None:
        raise ValueError("communication models require a graph backend")

    functional = DesignCandidate(
        "functional region",
        analysis.functional_atoms,
        tuple(
            sorted(_groups(analysis.functional_atoms, analysis.receptor.atom_groups))
        ),
    )
    receivers = ()
    sources, contrasts, comparable = {}, {}, set()
    if analysis.regional is not None:
        priorities = analysis.regional.functional
        receivers = priorities.receiver_atoms
        sources = {
            site.site_id: site.source_atoms
            for site in priorities.configurations[0].assessment.sites
        }
        contrasts = {site.site_id: site.contrasts for site in analysis.regional.sites}
        comparable = set(priorities.rank_ranges)
    distances = (
        {}
        if geometry is None
        else _nearest_distances(geometry, analysis.receptor, receivers, get_value)
    )

    distal = {
        site.site_id: site
        for site in analysis.candidates
        if _disjoint(site, functional)
    }
    pocket_distances = {
        label: fmean(distances[atom] for atom in sources[label])
        for label in distal
        if label in comparable and set(sources[label]) <= distances.keys()
    }
    pockets = []
    for site in analysis.candidates:
        label = site.site_id
        source_atoms = sources.get(label, ())
        mean_distance = pocket_distances.get(label)
        controls, responses, score = (), (), None
        if label not in distal:
            status = "overlaps_functional_region"
        elif label not in comparable:
            status = "no_comparable_prs"
        elif mean_distance is None:
            status = "missing_distances"
        else:
            size = len(source_atoms)
            controls = tuple(
                peer
                for peer, peer_distance in pocket_distances.items()
                if peer != label
                and _disjoint(site, distal[peer])
                and max(size, len(sources[peer])) / min(size, len(sources[peer]))
                <= max_size_ratio
                and abs(mean_distance - peer_distance) <= tolerance
            )
            status = "insufficient_controls"
            if len(controls) >= count:
                responses = _matched_responses(label, controls, contrasts)
                score = min(row.excess_prs for row in responses)
                status = "ranked"
        pockets.append(
            MatchedPocket(
                site, source_atoms, mean_distance, controls, responses, score, status
            )
        )

    ranks = {
        "distal_functional_prs": _score_ranks(
            {
                site.site_id: analysis.scores["functional_prs"][site.site_id]
                if site.site_id in distal
                else None
                for site in analysis.candidates
            }
        ),
        "matched_pocket_contrast": _score_ranks(
            {pocket.site.site_id: pocket.score for pocket in pockets}
        ),
    }
    selected = method = communication = None
    for name in ("matched_pocket_contrast", "distal_functional_prs"):
        leader = next((label for label, rank in ranks[name].items() if rank == 1), None)
        if leader is not None:
            selected, method = distal[leader], name
            options = (
                communication_models,
                graph_backend,
                max_paths,
                min_abs_correlation,
            )
            communication = _leading_communication(
                selected, options, analysis.receptor, analysis.functional_atoms
            )
            break
    return DistalSitePriorities(
        tuple(pockets),
        ranks,
        selected,
        method,
        communication,
        receivers,
        max_size_ratio,
        tolerance,
        "nm",
        count,
        geometry.provenance if geometry is not None else None,
    )
