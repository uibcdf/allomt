"""Measure geometric support for fixed allosteric routes across conformations."""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise
from math import isfinite
from numbers import Real
from typing import Literal

from .communication import _aligned_axis, _check_residue_axis
from .site_assessment import ReceptorContext, _atoms, _index


@dataclass(frozen=True)
class RouteContactFrame:
    """Contacts and available nodes on the ensemble's original atom axis."""

    structure_index: int
    contacts: Iterable[tuple[int, int]]
    weight: float = 1.0
    observed_atoms: Iterable[int] | None = None


@dataclass(frozen=True)
class RouteContactEnsemble:
    """A declared frame cohort, contact definition and atom correspondence."""

    receptor: ReceptorContext
    node_atoms: Sequence[int]
    frames: Iterable[RouteContactFrame]
    contact_definition: str
    weight_provenance: str
    reference_atoms: Sequence[int] | None = None


@dataclass(frozen=True)
class ContactSupport:
    """Counts, weight coverage and bounds from missing contact observations."""

    observed_frames: int
    supporting_frames: int
    observed_weight: float
    supporting_weight: float
    coverage: float | None
    support_in_observed: float | None
    support_bounds: tuple[float, float] | None


@dataclass(frozen=True)
class RouteEdgeSupport:
    """The marginal contact support of one edge on the reference axis."""

    atoms: tuple[int, int]
    support: ContactSupport


@dataclass(frozen=True)
class EnsembleRouteSupport:
    """Joint route and marginal edge support for a declared ensemble."""

    receptor: ReceptorContext
    reference_to_ensemble_atoms: dict[int, int]
    frame_weights: dict[int, float]
    total_weight: float
    weight_provenance: str
    route_support: dict[str, ContactSupport]
    edge_support: tuple[RouteEdgeSupport, ...]
    node_coverage: dict[int, float | None]


@dataclass(frozen=True)
class RouteSupportChange:
    """Condition-minus-baseline support bounds across the declared samples."""

    difference_in_observed: float | None
    difference_bounds: tuple[float, float] | None
    direction: Literal[
        "increased", "decreased", "unchanged", "unresolved", "unavailable"
    ]


@dataclass(frozen=True)
class EnsembleRouteComparison:
    """Fixed reference routes and their weighted geometric support by condition."""

    reference: ReceptorContext
    routes: dict[str, tuple[int, ...]]
    contact_definition: str
    ensembles: dict[str, EnsembleRouteSupport]
    baseline: str | None
    changes: dict[str, dict[str, RouteSupportChange]]


@dataclass
class _Counts:
    observed_frames: int = 0
    supporting_frames: int = 0
    observed_weight: float = 0.0
    supporting_weight: float = 0.0

    def observe(self, weight, present):
        self.observed_frames += 1
        self.observed_weight += weight
        if present:
            self.supporting_frames += 1
            self.supporting_weight += weight

    def summarize(self, total):
        observed, supported = self.observed_weight, self.supporting_weight
        coverage = observed / total if total else None
        conditional = supported / observed if observed else None
        limits = (
            (supported / total, min(1.0, (supported + (total - observed)) / total))
            if total
            else None
        )
        return ContactSupport(
            self.observed_frames,
            self.supporting_frames,
            observed,
            supported,
            coverage,
            conditional,
            limits,
        )


def _edge(first, second):
    return (first, second) if first < second else (second, first)


def _frame_contacts(frame, native_to_reference, checked_nodes):
    observed = native_to_reference.keys()
    if frame.observed_atoms is not None:
        atoms = tuple(frame.observed_atoms)
        observed = (
            set(_atoms(atoms, "observed atoms", checked_nodes)) if atoms else set()
        )
        if observed - native_to_reference.keys():
            raise ValueError("observed atoms must belong to the declared ensemble axis")
    contacts = set()
    for first, second in frame.contacts:
        first = _index(first, "contact atom")
        second = _index(second, "contact atom")
        if first == second or first not in observed or second not in observed:
            raise ValueError("contacts must connect distinct observed nodes")
        contacts.add(_edge(native_to_reference[first], native_to_reference[second]))
    return {native_to_reference[atom] for atom in observed}, contacts


def _measure_ensemble(ensemble, reference, routes, route_edges, needed_nodes, edges):
    native, aligned = _aligned_axis(ensemble, reference)
    correspondence = dict(zip(native, aligned, strict=True))
    size = len(ensemble.receptor.atom_groups)
    weights, total = {}, 0.0
    route_counts = {label: _Counts() for label in routes}
    edge_counts = {pair: _Counts() for pair in edges}
    node_weights = dict.fromkeys(needed_nodes, 0.0)
    for frame in ensemble.frames:
        index = _index(frame.structure_index, "structure index")
        if index in weights:
            raise ValueError("each structure index may appear only once per ensemble")
        weight = frame.weight
        if (
            isinstance(weight, bool)
            or not isinstance(weight, Real)
            or not isfinite(weight)
            or weight < 0
        ):
            raise ValueError("frame weights must be finite nonnegative numbers")
        weight = float(weight)
        weights[index] = weight
        total += weight
        observed, contacts = _frame_contacts(frame, correspondence, size)
        for atom in needed_nodes & observed:
            node_weights[atom] += weight
        for pair, counts in edge_counts.items():
            if pair[0] in observed and pair[1] in observed:
                counts.observe(weight, pair in contacts)
        for label, nodes in routes.items():
            if all(atom in observed for atom in nodes):
                route_counts[label].observe(weight, route_edges[label] <= contacts)
    if not isfinite(total):
        raise ValueError("ensemble total weight must be finite")
    return EnsembleRouteSupport(
        ensemble.receptor,
        dict(zip(aligned, native, strict=True)),
        weights,
        total,
        ensemble.weight_provenance,
        {label: counts.summarize(total) for label, counts in route_counts.items()},
        tuple(
            RouteEdgeSupport(pair, counts.summarize(total))
            for pair, counts in edge_counts.items()
        ),
        {
            atom: value / total if total else None
            for atom, value in node_weights.items()
        },
    )


def _compare_support(current, baseline):
    conditional = None
    if (
        current.support_in_observed is not None
        and baseline.support_in_observed is not None
    ):
        conditional = current.support_in_observed - baseline.support_in_observed
    if current.support_bounds is None or baseline.support_bounds is None:
        return RouteSupportChange(conditional, None, "unavailable")
    low = current.support_bounds[0] - baseline.support_bounds[1]
    high = current.support_bounds[1] - baseline.support_bounds[0]
    if low > 0:
        direction = "increased"
    elif high < 0:
        direction = "decreased"
    elif low == high == 0:
        direction = "unchanged"
    else:
        direction = "unresolved"
    return RouteSupportChange(conditional, (low, high), direction)


def compare_ensemble_routes(
    ensembles: Mapping[str, RouteContactEnsemble],
    *,
    reference: ReceptorContext,
    routes: Mapping[str, Iterable[int]],
    baseline: str | None = None,
) -> EnsembleRouteComparison:
    """Compare simultaneous contact support of fixed routes across conditions.

    Define loopless routes on the original reference atom axis with one node
    per residue. Supply each condition's original node axis, its partial
    correspondence to the reference when needed, and frames with the same
    declared contact definition. ``observed_atoms=None`` means every node on
    that ensemble's axis was observed in a frame. An empty selection means
    the frame is unavailable and its weight still contributes to coverage.

    A route is observed when all its nodes are available. It is supported
    when every consecutive contact occurs in that frame. Each outcome retains
    the observed and supporting counts and weight, the support among observed
    frames, and the support bounds including missing positive weight. Marginal
    edge support and node coverage remain available for inspection. With a
    baseline, direction uses the bounds of the full-sample support difference.
    Frame weights and condition assignments are caller supplied. Fractions
    and bounds summarize the input samples and their coverage.
    """
    for values, name in ((ensembles, "ensembles"), (routes, "routes")):
        if not values or any(
            not isinstance(label, str) or not label.strip() for label in values
        ):
            raise ValueError(f"supply {name} with nonempty labels")
    if baseline is not None and baseline not in ensembles:
        raise ValueError("the baseline must identify a declared ensemble")
    paths = {
        label: _atoms(atoms, f"route {label!r}", len(reference.atom_groups))
        for label, atoms in routes.items()
    }
    for path in paths.values():
        if len(path) < 2:
            raise ValueError("a route must connect at least two distinct residues")
        _check_residue_axis(path, reference)
    definitions = set()
    for ensemble in ensembles.values():
        for value in (ensemble.contact_definition, ensemble.weight_provenance):
            if not isinstance(value, str) or not value.strip():
                raise ValueError(
                    "declare a contact definition and weight provenance for each ensemble"
                )
        definitions.add(ensemble.contact_definition)
    if len(definitions) != 1:
        raise ValueError("ensemble comparisons require the same contact definition")
    route_edges = {
        label: {_edge(*pair) for pair in pairwise(path)}
        for label, path in paths.items()
    }
    edges = sorted(set.union(*route_edges.values()))
    nodes = set().union(*paths.values())
    evidence = {
        label: _measure_ensemble(ensemble, reference, paths, route_edges, nodes, edges)
        for label, ensemble in ensembles.items()
    }
    changes = {}
    if baseline is not None:
        reference_support = evidence[baseline].route_support
        changes = {
            label: {
                route: _compare_support(support, reference_support[route])
                for route, support in outcome.route_support.items()
            }
            for label, outcome in evidence.items()
            if label != baseline
        }
    return EnsembleRouteComparison(
        reference, paths, definitions.pop(), evidence, baseline, changes
    )
