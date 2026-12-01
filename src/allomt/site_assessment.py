"""Interpret mapped perturbation responses for candidate allosteric sites."""

from collections.abc import Iterable, Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass
from math import isfinite, isnan
from numbers import Integral, Real
from statistics import fmean
from typing import Protocol


class _PerturbationResponse(Protocol):
    """Fields of an in-memory ElastNetMT perturbation response."""

    source_atoms: Sequence[int]
    receiver_atoms: Sequence[int]
    raw: Sequence[Sequence[float]]
    matrix: Sequence[Sequence[float]]
    normalized: bool
    n_modes: int
    total_modes: int
    metadata: dict
    attribution: dict

    def dci(self, *, functional_atoms: Sequence[int]) -> Sequence[float]: ...


def _index(value: int, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 0:
        raise ValueError(f"{name} must be a nonnegative integer index")
    return int(value)


@dataclass(frozen=True)
class ReceptorContext:
    """Identify one prepared receptor and its original atom-to-group map.

    ``atom_groups[i]`` is the molecule-wide group index of atom ``i``, or
    ``None`` or a MolSysMT NaN for an atom without a group assignment. Group indices are distinct
    from author residue labels. Use a source identity specific to the prepared
    atom order and coordinates. The caller supplies the source and its map.
    """

    source_id: str
    assembly: str
    atom_groups: tuple[int | None, ...]
    structure_index: int = 0
    chemical_state: str | int = "reference"

    def __post_init__(self):
        for name in ("source_id", "assembly"):
            value = getattr(self, name)
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"{name} must be a nonempty string")
        groups = tuple(
            None
            if group is None or (isinstance(group, Real) and group != group)
            else _index(group, "atom_groups")
            for group in self.atom_groups
        )
        if not groups:
            raise ValueError("atom_groups must describe at least one atom")
        object.__setattr__(self, "atom_groups", groups)
        object.__setattr__(
            self, "structure_index", _index(self.structure_index, "structure_index")
        )
        if isinstance(self.chemical_state, str):
            if not self.chemical_state.strip():
                raise ValueError("chemical_state must name a state")
        else:
            object.__setattr__(
                self, "chemical_state", _index(self.chemical_state, "chemical_state")
            )


@dataclass(frozen=True)
class ReceiverResponse:
    """Site-to-receiver evidence, with undefined summaries represented by None."""

    atom_index: int
    group_index: int | None
    mean_raw_prs: float | None
    mean_normalized_prs: float | None
    off_diagonal_pairs: int
    finite_normalized_pairs: int
    dci: float | None


@dataclass(frozen=True)
class SiteScore:
    """A supplied measurement with its definition, unit and source provenance."""

    quantity: str
    value: float | None
    unit: str
    method: str
    provenance: str

    def __post_init__(self):
        for name in ("quantity", "unit", "method", "provenance"):
            value = getattr(self, name)
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"{name} must be a nonempty string")
        if self.value is not None and not isfinite(self.value):
            raise ValueError("site score must be finite or None")


@dataclass(frozen=True)
class SiteResponse:
    """One candidate, with its original receptor selection and modeled response."""

    site_id: str
    site_atoms: tuple[int, ...]
    source_atoms: tuple[int, ...]
    unmapped_site_atoms: tuple[int, ...]
    overlapping_atoms: tuple[int, ...]
    overlapping_groups: tuple[int, ...]
    receivers: tuple[ReceiverResponse, ...]
    scores: tuple[SiteScore, ...]


@dataclass(frozen=True)
class SiteAssessment:
    """Candidate profiles from one PRS result and one declared receptor state."""

    receptor: ReceptorContext
    functional_atoms: tuple[int, ...]
    unmapped_functional_atoms: tuple[int, ...]
    response_source_atoms: tuple[int, ...]
    dci_baseline_sources: tuple[int, ...] | None
    raw_prs_unit: str
    normalized: bool
    n_modes: int
    total_modes: int
    model_metadata: dict
    attribution: dict
    sites: tuple[SiteResponse, ...]


def _atoms(values: Iterable[int], name: str, size: int) -> tuple[int, ...]:
    atoms = tuple(_index(atom, name) for atom in values)
    if not atoms or max(atoms) >= size or len(set(atoms)) != len(atoms):
        raise ValueError(f"{name} must contain distinct atoms on the receptor axis")
    return atoms


def _groups(atoms, atom_groups):
    return {atom_groups[atom] for atom in atoms if atom_groups[atom] is not None}


def _project(atoms, axis, atom_groups):
    modeled = set(axis)
    groups = _groups((atom for atom in atoms if atom not in modeled), atom_groups)
    selected_atoms = set(atoms)
    positions = tuple(
        position
        for position, atom in enumerate(axis)
        if atom in selected_atoms or atom_groups[atom] in groups
    )
    mapped_atoms = {axis[position] for position in positions}
    mapped_groups = _groups(mapped_atoms, atom_groups)
    unmapped = tuple(
        atom
        for atom in atoms
        if atom not in mapped_atoms and atom_groups[atom] not in mapped_groups
    )
    return positions, unmapped


def _check_node_map(metadata, receptor, required_atoms, response_name):
    node_map = metadata.get("node_map") or {}
    atoms = node_map.get("atom_index")
    groups = node_map.get("group_index")
    if atoms is None or groups is None:
        raise ValueError(
            f"{response_name} metadata must include original atom and group indices"
        )
    atoms = _atoms(atoms, "model node map", len(receptor.atom_groups))
    expected_groups = tuple(receptor.atom_groups[atom] for atom in atoms)
    if tuple(groups) != expected_groups or not set(required_atoms) <= set(atoms):
        raise ValueError(
            f"{response_name} node map does not agree with the receptor atom-to-group map"
        )
    return atoms


def _check_response(response, receptor, sources, receivers):
    metadata = response.metadata
    if metadata.get("source_frame") != receptor.structure_index:
        raise ValueError("PRS source_frame must match the receptor structure_index")
    _check_node_map(metadata, receptor, sources + receivers, "PRS")
    unit = metadata.get("units")
    if not isinstance(unit, str) or not unit.strip():
        raise ValueError("PRS metadata must declare the raw response units")
    for matrix in (response.raw, response.matrix):
        if len(matrix) != len(sources) or any(
            len(row) != len(receivers) for row in matrix
        ):
            raise ValueError("PRS matrix must have source rows and receiver columns")
    return unit


def _value(value):
    value = float(value)
    if isnan(value):
        return None
    if not isfinite(value) or value < 0:
        raise ValueError("PRS and DCI values must be nonnegative and finite or NaN")
    return value


def _receiver_profile(
    response, receiver_positions, rows, sources, receivers, groups, dci
):
    profiles = []
    for column in receiver_positions:
        atom = receivers[column]
        pairs = [row for row in rows if sources[row] != atom]
        raw = [_value(response.raw[row][column]) for row in pairs]
        if None in raw:
            raise ValueError("raw PRS values on evaluated pairs must be finite")
        normalized = (
            [_value(response.matrix[row][column]) for row in pairs]
            if response.normalized
            else []
        )
        normalized = [value for value in normalized if value is not None]
        profiles.append(
            ReceiverResponse(
                atom,
                groups[atom],
                fmean(raw) if raw else None,
                fmean(normalized) if normalized else None,
                len(pairs),
                len(normalized),
                _value(dci[column]) if dci is not None else None,
            )
        )
    return tuple(profiles)


def assess_sites(
    response: _PerturbationResponse,
    *,
    receptor: ReceptorContext,
    sites: Mapping[str, Iterable[int]],
    functional_atoms: Iterable[int],
    dci_baseline_sources: Iterable[int] | None = None,
    site_scores: Mapping[str, Iterable[SiteScore]] | None = None,
) -> SiteAssessment:
    """Assess candidate sites against a functional region on a prepared receptor.

    Pass the ElastNetMT result from a live model or ``PerturbationResponse.load``.
    Interpret its axes on the same prepared receptor used for the selections.
    Atom indices refer to that original receptor. A selected atom already on a
    response axis keeps its identity. Other selected atoms project to modeled
    atoms in their group when available. Result axes retain the provider order.
    The full original site atom selection can be used for feature capture on
    the declared receptor frame and state. Optional ``site_scores`` retain
    measurements such as pocket geometry and ESSA/APOP scores on the same site IDs.

    Raw and dimensionless normalized PRS means omit same-atom pairs. Undefined
    normalized values are omitted and counted through the finite pair count.
    DCI is requested by declaring exactly the source population of the supplied
    response. ElastNetMT calculates its dimensionless RMS ratio with its own
    diagonal convention. Coverage gaps and overlaps remain visible. A profile
    describes mechanical response to a modeled perturbation.
    """
    groups = receptor.atom_groups
    size = len(groups)
    sources = _atoms(response.source_atoms, "PRS sources", size)
    receivers = _atoms(response.receiver_atoms, "PRS receivers", size)
    unit = _check_response(response, receptor, sources, receivers)
    functional = _atoms(functional_atoms, "functional_atoms", size)
    columns, unmapped_functional = _project(functional, receivers, groups)
    functional_groups = _groups(functional, groups)
    functional_set = set(functional)
    if site_scores is None:
        site_scores = {}
    if site_scores.keys() - sites.keys():
        raise ValueError("site scores must refer to declared site identifiers")
    baseline = None
    if dci_baseline_sources is not None:
        declared = _atoms(dci_baseline_sources, "dci_baseline_sources", size)
        if set(declared) != set(sources):
            raise ValueError(
                "DCI baseline must match the supplied PRS source population"
            )
        baseline = sources

    profiles = []
    for site_id, selection in sites.items():
        if not isinstance(site_id, str) or not site_id.strip():
            raise ValueError("site identifiers must be nonempty strings")
        site_atoms = _atoms(selection, f"site {site_id!r}", size)
        scores = tuple(site_scores.get(site_id, ()))
        if any(not isinstance(score, SiteScore) for score in scores):
            raise TypeError("site scores must be SiteScore records")
        rows, unmapped = _project(site_atoms, sources, groups)
        site_sources = tuple(sources[row] for row in rows)
        dci = None
        if baseline is not None and site_sources and columns:
            dci = response.dci(functional_atoms=site_sources)
            if len(dci) != len(receivers):
                raise ValueError("DCI values must follow the PRS receiver axis")
        profiles.append(
            SiteResponse(
                site_id,
                site_atoms,
                site_sources,
                unmapped,
                tuple(atom for atom in site_atoms if atom in functional_set),
                tuple(sorted(_groups(site_atoms, groups) & functional_groups)),
                _receiver_profile(
                    response, columns, rows, sources, receivers, groups, dci
                ),
                scores,
            )
        )
    return SiteAssessment(
        receptor,
        functional,
        unmapped_functional,
        sources,
        baseline,
        unit,
        response.normalized,
        response.n_modes,
        response.total_modes,
        deepcopy(response.metadata),
        deepcopy(response.attribution),
        tuple(profiles),
    )
