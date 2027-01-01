"""Joint intermediate deletion in fixed residue communication hypotheses."""

from dataclasses import dataclass
from math import exp, fsum

from ._ackredit import CitedResult, record
from ._references import NETWORK
from .communication import (
    CommunicationModel,
    RouteStep,
    _aligned_axis,
    _contacts,
    _correlation_threshold,
)
from .site_assessment import ReceptorContext, _atoms


@dataclass(frozen=True)
class RouteMaskOutcome:
    masked_atoms: tuple[int, ...]
    connected: bool
    path: tuple[int, ...] | None
    cost: float | None
    relative_path_strength: float | None
    status: str


@dataclass(frozen=True)
class PairedRouteMasks(CitedResult):
    reference: ReceptorContext
    model_receptor: ReceptorContext
    atom_map: tuple[tuple[int, int], ...]
    provenance: str
    source_atom: int
    target_atom: int
    first_atom: int
    second_atom: int
    min_abs_correlation: float
    contacts: tuple[RouteStep, ...]
    outcomes: tuple[RouteMaskOutcome, ...]
    relative_strength_interaction: float | None
    connectivity_pattern: str


def assess_paired_route_masks(
    model,
    *,
    reference,
    source_atom,
    target_atom,
    first_atom,
    second_atom,
    graph_backend,
    min_abs_correlation=0.0,
):
    """Compare baseline, two single masks and their joint mask on one fixed graph.

    Reuse the contact-filtered -log(abs(correlation)) model; NetworkX finds the
    strongest surviving path. Normalize path-product strength to baseline and
    report q_AB-q_A-q_B+1. Keep exact disconnection separate from numeric underflow
    and an initially disconnected baseline. This is a graph-deletion contrast,
    not mutation energetics, genetic epistasis or a prediction of functional sign.
    Correlations do not relax after masking; endpoints cannot be masked.
    """
    if not isinstance(reference, ReceptorContext) or not isinstance(
        model, CommunicationModel
    ):
        raise TypeError("supply a CommunicationModel and reference ReceptorContext")
    threshold = _correlation_threshold(min_abs_correlation)
    atoms, aligned = _aligned_axis(model, reference)
    selected = _atoms(
        (source_atom, target_atom, first_atom, second_atom),
        "endpoints and masks",
        len(reference.atom_groups),
    )
    if len(selected) != 4 or any(atom not in aligned for atom in selected):
        raise ValueError("endpoints and masks must be four distinct mapped nodes")
    source, target, first, second = selected
    steps = _contacts(model, atoms, aligned, threshold)
    graph = graph_backend.Graph()
    graph.add_nodes_from(sorted(aligned))
    graph.add_weighted_edges_from(
        (
            (a, b, row.cost)
            for (a, b), row in sorted(steps.items())
            if row.status == "eligible"
        ),
        weight="cost",
    )
    outcomes = []
    baseline_cost = None
    for masks in ((), (first,), (second,), (first, second)):
        masked = graph.copy()
        masked.remove_nodes_from(masks)
        connected = graph_backend.has_path(masked, source, target)
        path, cost, strength = None, None, None
        status = "disconnected"
        if connected:
            path = tuple(
                graph_backend.shortest_path(masked, source, target, weight="cost")
            )
            cost = fsum(
                steps[tuple(sorted((a, b)))].cost for a, b in zip(path, path[1:])
            )
            if not masks:
                baseline_cost = cost
            difference = max(0.0, cost - baseline_cost)
            strength = exp(-difference)
            status = "connected" if strength else "below_float_range"
            if not strength:
                strength = None
        elif baseline_cost is not None:
            strength = 0.0
        outcomes.append(
            RouteMaskOutcome(masks, connected, path, cost, strength, status)
        )
    base, a, b, both = outcomes
    if not base.connected:
        pattern = "baseline_disconnected"
    elif a.connected and b.connected and not both.connected:
        pattern = "joint_only_disconnection"
    elif not a.connected and not b.connected:
        pattern = "either_single_disconnects"
    elif not a.connected or not b.connected:
        pattern = "one_single_disconnects"
    else:
        pattern = "all_connected"
    interaction = (
        None
        if any(o.relative_path_strength is None for o in outcomes)
        else fsum(
            (
                both.relative_path_strength,
                -a.relative_path_strength,
                -b.relative_path_strength,
                1.0,
            )
        )
    )
    return PairedRouteMasks(
        reference,
        model.receptor,
        tuple(zip(aligned, atoms, strict=True)),
        model.provenance,
        source,
        target,
        first,
        second,
        threshold,
        tuple(steps[p] for p in sorted(steps)),
        tuple(outcomes),
        interaction,
        pattern,
        attribution=record(
            "assess_paired_route_masks",
            (
                NETWORK,
                "fixed contact-correlation path costs with paired intermediate masks",
            ),
            graph_backend=graph_backend,
        ),
    )
