"""Compare a specified site perturbation with an aligned structural change."""

from collections.abc import Callable, Iterable, Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass
from itertools import chain
from math import fsum, hypot, isfinite
from numbers import Real
from typing import Protocol

from .site_assessment import ReceptorContext, _atoms, _check_node_map, _project


class _ForceResponse(Protocol):
    node_atom_indices: Sequence[int]
    source_atom_indices: Sequence[int]
    forces: Sequence[Sequence[float]]
    response: Sequence[Sequence[float]]
    parameters: dict
    attribution: dict


@dataclass(frozen=True)
class ReceiverMotion:
    """Signed directional agreement on an exactly matched atom pair."""

    reference_atom: int
    observed_atom: int
    signed_cosine: float | None


@dataclass(frozen=True)
class SiteMotionComparison:
    """Mechanical evidence for a site perturbation and a structural change."""

    site_id: str
    reference_receptor: ReceptorContext
    observed_receptor: ReceptorContext
    site_atoms: tuple[int, ...]
    source_atoms: tuple[int, ...]
    forces: tuple[tuple[float, float, float], ...]
    functional_atoms: tuple[int, ...]
    unmodeled_atoms: tuple[int, ...]
    unobserved_atoms: tuple[int, ...]
    receivers: tuple[ReceiverMotion, ...]
    signed_cosine: float | None
    alignment: str
    model_parameters: dict
    attribution: dict


def _vectors(values, atoms, name):
    message = f"{name} must contain one finite Cartesian vector per atom"
    try:
        rows = tuple(tuple(row) for row in values)
    except TypeError as error:
        raise ValueError(message) from error
    if len(rows) != len(atoms) or any(
        len(row) != 3
        or any(not isinstance(value, Real) or not isfinite(value) for value in row)
        for row in rows
    ):
        raise ValueError(message)
    return tuple(tuple(map(float, row)) for row in rows)


def _cosine(left, right):
    left_scale = max(map(abs, left), default=0.0)
    right_scale = max(map(abs, right), default=0.0)
    if left_scale == 0.0 or right_scale == 0.0:
        return None
    left = tuple(value / left_scale for value in left)
    right = tuple(value / right_scale for value in right)
    cosine = fsum(a * b for a, b in zip(left, right, strict=True)) / (
        hypot(*left) * hypot(*right)
    )
    return max(-1.0, min(1.0, cosine))


def compare_site_motion(
    force_response: _ForceResponse,
    *,
    reference_receptor: ReceptorContext,
    observed_receptor: ReceptorContext,
    site_id: str,
    site_atoms: Iterable[int],
    functional_atoms: Iterable[int],
    atom_map: Mapping[int, int],
    observed_atoms: Iterable[int],
    observed_displacements: object,
    alignment: str,
    get_value: Callable[..., Iterable[Iterable[float]]],
) -> SiteMotionComparison:
    """Compare directional force response and structural motion at a functional region.

    Use a live or reopened ElastNetMT ``ForceResponseSamples``. Site and
    functional selections use original reference atom indices. All forces must
    lie on the selected site or its projected modeled groups. The provider's
    raw Cartesian response defines the direction in its reference frame.

    Supply observed minus reference displacements as a length quantity already
    aligned in that frame. Provide their observed atom order and the explicit
    reference-to-observed atom map. Describe the alignment and its anchors in
    ``alignment``. Pass ``pyunitwizard.get_value`` for explicit extraction in nm.

    Receiver cosines are dimensionless and use exact atom matches. The regional
    cosine uses the concatenated vectors from all matched receivers. Missing
    matches remain visible. Cosines with a zero vector or empty match are None.
    """
    if not isinstance(site_id, str) or not site_id.strip():
        raise ValueError("site_id must be a nonempty string")
    if not isinstance(alignment, str) or not alignment.strip():
        raise ValueError("alignment must record how the observations were aligned")

    groups = reference_receptor.atom_groups
    selected = _atoms(site_atoms, "site_atoms", len(groups))
    functional = _atoms(functional_atoms, "functional_atoms", len(groups))
    modeled = _atoms(
        force_response.node_atom_indices, "force response nodes", len(groups)
    )
    sources = _atoms(force_response.source_atom_indices, "force sources", len(groups))
    parameters = force_response.parameters
    source_frame = parameters.get("source_structure_index")
    source_size = parameters.get("source_atom_count")
    if source_frame != reference_receptor.structure_index or source_size != len(groups):
        raise ValueError("force response must match the reference frame and atom count")
    model_atoms = _check_node_map(
        parameters.get("model") or {}, reference_receptor, sources, "force response"
    )
    if model_atoms != modeled:
        raise ValueError("force response vectors must follow the model node map")
    if parameters.get("force_units") != "normalized spring units":
        raise ValueError("force response must declare normalized spring units")
    source_positions, _ = _project(selected, sources, groups)
    if len(source_positions) != len(sources):
        raise ValueError("force sources must lie on the selected site")

    forces = _vectors(force_response.forces, sources, "forces")
    model_vectors = dict(
        zip(
            modeled,
            _vectors(force_response.response, modeled, "force response"),
            strict=True,
        )
    )
    observed_size = len(observed_receptor.atom_groups)
    observed_axis = _atoms(observed_atoms, "observed_atoms", observed_size)
    observed_nm = get_value(observed_displacements, to_unit="nm")
    observed_vectors = dict(
        zip(
            observed_axis,
            _vectors(observed_nm, observed_axis, "observed displacements"),
            strict=True,
        )
    )
    mapped = {
        atom: atom_map[atom]
        for atom in functional
        if atom in model_vectors and atom in atom_map
    }
    if mapped:
        observed_ids = _atoms(mapped.values(), "mapped observed atoms", observed_size)
        mapped = dict(zip(mapped, observed_ids, strict=True))
    pairs = [
        (atom, member) for atom, member in mapped.items() if member in observed_vectors
    ]
    receivers = tuple(
        ReceiverMotion(
            atom, member, _cosine(model_vectors[atom], observed_vectors[member])
        )
        for atom, member in pairs
    )
    matched = {atom for atom, _ in pairs}
    region_cosine = _cosine(
        tuple(chain.from_iterable(model_vectors[atom] for atom, _ in pairs)),
        tuple(chain.from_iterable(observed_vectors[member] for _, member in pairs)),
    )
    return SiteMotionComparison(
        site_id=site_id,
        reference_receptor=reference_receptor,
        observed_receptor=observed_receptor,
        site_atoms=selected,
        source_atoms=sources,
        forces=forces,
        functional_atoms=functional,
        unmodeled_atoms=tuple(atom for atom in functional if atom not in model_vectors),
        unobserved_atoms=tuple(
            atom for atom in functional if atom in model_vectors and atom not in matched
        ),
        receivers=receivers,
        signed_cosine=region_cosine,
        alignment=alignment,
        model_parameters=deepcopy(parameters),
        attribution=deepcopy(force_response.attribution),
    )
