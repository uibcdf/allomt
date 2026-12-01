"""Compare allosteric pocket responses with distance-matched residue controls."""

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from math import isfinite
from statistics import fmean, median

from .design_workflow import DesignCandidate
from .matched_sites import FunctionalDistances, _disjoint, _nearest_distances
from .site_assessment import (
    ReceptorContext,
    _atoms,
    _check_response,
    _groups,
    _index,
    _PerturbationResponse,
    _project,
    _value,
)
from .site_prioritization import _score_ranks


@dataclass(frozen=True)
class ResidueControlSet:
    """One modeled source and its eligible controls on the original atom axis."""

    source_atom: int
    distance_nm: float
    control_atoms: tuple[int, ...]


@dataclass(frozen=True)
class ResidueMatchedResponse:
    """Dimensionless site response and distance-matched baseline in one model."""

    configuration: str
    functional_prs: float
    expected_prs: float
    excess_prs: float


@dataclass(frozen=True)
class ResidueMatchedPocket:
    """A candidate, matched residue controls and their mechanical comparison."""

    site: DesignCandidate
    modeled_sources: tuple[int, ...]
    controls: tuple[ResidueControlSet, ...]
    responses: tuple[ResidueMatchedResponse, ...]
    score: float | None
    status: str


@dataclass(frozen=True)
class ResidueMatchedPriorities:
    """Candidate responses compared against each one's distance-matched baseline."""

    receptor: ReceptorContext
    functional_atoms: tuple[int, ...]
    functional_receivers: tuple[int, ...]
    control_source_atoms: tuple[int, ...]
    configurations: tuple[str, ...]
    pockets: tuple[ResidueMatchedPocket, ...]
    ranks: dict[str, dict[str, int | None]]
    distance_tolerance_nm: float
    distance_unit: str
    minimum_controls: int
    distance_provenance: str | None


def _response_axes(response, receptor, functional):
    size = len(receptor.atom_groups)
    sources = _atoms(response.source_atoms, "PRS sources", size)
    receivers = _atoms(response.receiver_atoms, "PRS receivers", size)
    _check_response(response, receptor, sources, receivers)
    if not response.normalized:
        raise ValueError("residue matching requires self-normalized PRS")
    if len(_groups(sources, receptor.atom_groups)) != len(sources):
        raise ValueError("residue matching requires one modeled source per residue")
    columns, _ = _project(functional, receivers, receptor.atom_groups)
    return sources, {receivers[index]: index for index in columns}


def _source_means(matrix, sources, receiver_columns, functional, groups):
    if not receiver_columns:
        return {}
    excluded_atoms = set(functional.atoms)
    excluded_groups = set(functional.groups)
    means = {}
    for atom, row in zip(sources, matrix, strict=True):
        if atom in excluded_atoms or groups[atom] in excluded_groups:
            continue
        values = [_value(row[column]) for column in receiver_columns]
        if None not in values:
            means[atom] = fmean(values)
    return means


def _compare_pocket(
    site, functional, source_axes, means, distances, pool, tolerance, count, groups
):
    if not _disjoint(site, functional):
        return ResidueMatchedPocket(
            site, (), (), (), None, "overlaps_functional_region"
        )

    projections = []
    for axis in source_axes:
        rows, _ = _project(site.atoms, axis, groups)
        projections.append({axis[row] for row in rows})
    union = set.union(*projections) if projections else set()
    sources = tuple(sorted(union))
    if any(projection != union for projection in projections):
        return ResidueMatchedPocket(
            site, sources, (), (), None, "different_source_atoms"
        )
    if not sources or any(set(sources) - values.keys() for values in means.values()):
        return ResidueMatchedPocket(site, sources, (), (), None, "no_comparable_prs")
    if set(sources) - distances.keys():
        return ResidueMatchedPocket(site, sources, (), (), None, "missing_distances")

    eligible = tuple(atom for atom in pool if groups[atom] not in site.groups)
    controls = tuple(
        ResidueControlSet(
            source,
            distances[source],
            tuple(
                control
                for control in eligible
                if abs(distances[source] - distances[control]) <= tolerance
            ),
        )
        for source in sources
    )
    if any(len(match.control_atoms) < count for match in controls):
        return ResidueMatchedPocket(
            site, sources, controls, (), None, "insufficient_controls"
        )

    responses = []
    for label, values in means.items():
        observed = fmean(values[source] for source in sources)
        expected = fmean(
            median(values[control] for control in match.control_atoms)
            for match in controls
        )
        responses.append(
            ResidueMatchedResponse(label, observed, expected, observed - expected)
        )
    return ResidueMatchedPocket(
        site,
        sources,
        controls,
        tuple(responses),
        min(row.excess_prs for row in responses),
        "ranked",
    )


def prioritize_residue_matched_sites(
    responses: Mapping[str, _PerturbationResponse],
    *,
    receptor: ReceptorContext,
    sites: Mapping[str, Iterable[int]],
    functional_atoms: Iterable[int],
    geometry: FunctionalDistances | None,
    distance_tolerance: object,
    get_value: Callable[..., object],
    minimum_controls: int = 3,
) -> ResidueMatchedPriorities:
    """Rank sites by excess PRS over a distance-matched residue baseline.

    Supply self-normalized PRS on one prepared receptor with one source atom
    per modeled residue. Use a full eligible source population. Retain the
    intersection of modeled functional receivers and require finite PRS to
    them all. Each candidate must be distal and use identical modeled sources
    across configurations.

    For each modeled candidate source, use all eligible control residues within
    the declared tolerance of its nearest-functional-receiver distance. Exclude
    the candidate and functional residues. Every source needs at least the
    declared control count. Reuse these sets across configurations. Compare the
    observed mean against the equally weighted mean of the control medians.
    Rank by minimum excess across configurations. Control sets can intersect
    and describe a distance-matched baseline, without a significance estimate.
    """
    tolerance = float(get_value(distance_tolerance, to_unit="nm"))
    count = _index(minimum_controls, "minimum_controls")
    if not count or not isfinite(tolerance) or tolerance < 0:
        raise ValueError(
            "supply a finite nonnegative distance and positive control count"
        )
    groups = receptor.atom_groups
    size = len(groups)
    functional = _atoms(functional_atoms, "functional_atoms", size)
    candidates = {}
    for label, selection in sites.items():
        if not isinstance(label, str) or not label.strip():
            raise ValueError("candidate site IDs must be nonempty strings")
        atoms = _atoms(selection, f"site {label!r}", size)
        candidates[label] = DesignCandidate(
            label, atoms, tuple(sorted(_groups(atoms, groups)))
        )
    if any(not isinstance(label, str) or not label.strip() for label in responses):
        raise ValueError("configuration labels must be nonempty strings")

    axes = {
        label: _response_axes(response, receptor, functional)
        for label, response in responses.items()
    }
    common = (
        set.intersection(*(set(columns) for _, columns in axes.values()))
        if axes
        else set()
    )
    receivers = tuple(sorted(common))
    exclusion_atoms = tuple(dict.fromkeys(functional + receivers))
    exclusion = DesignCandidate(
        "functional region",
        exclusion_atoms,
        tuple(sorted(_groups(exclusion_atoms, groups))),
    )
    means = {
        label: _source_means(
            responses[label].matrix,
            sources,
            tuple(columns[atom] for atom in receivers),
            exclusion,
            groups,
        )
        for label, (sources, columns) in axes.items()
    }
    distances = (
        _nearest_distances(geometry, receptor, receivers, get_value)
        if geometry is not None and receivers
        else {}
    )
    pool = tuple(
        sorted(set(distances).intersection(*(set(values) for values in means.values())))
    )
    source_axes = tuple(sources for sources, _ in axes.values())
    pockets = tuple(
        _compare_pocket(
            site,
            exclusion,
            source_axes,
            means,
            distances,
            pool,
            tolerance,
            count,
            groups,
        )
        for site in candidates.values()
    )
    return ResidueMatchedPriorities(
        receptor,
        functional,
        receivers,
        pool,
        tuple(responses),
        pockets,
        {
            "residue_matched_contrast": _score_ranks(
                {pocket.site.site_id: pocket.score for pocket in pockets}
            )
        },
        tolerance,
        "nm",
        count,
        geometry.provenance if geometry is not None else None,
    )
