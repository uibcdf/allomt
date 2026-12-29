"""Measure geometric support for fixed allosteric routes across conformations."""

from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from itertools import pairwise
from math import fsum, isclose, isfinite, nextafter, ulp
from numbers import Real
from typing import Literal

from ._private.validation import _sequence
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
class RouteFamily:
    """One or more named routes with shared endpoints and optional masks."""

    route_labels: tuple[str, ...]
    mask_atoms: tuple[int, ...] = ()


@dataclass(frozen=True)
class ActiveRoutePattern:
    """The exact set of routes supported together on observed frames."""

    routes: tuple[str, ...]
    structure_indices: tuple[int, ...]
    weight: float

    @property
    def frames(self) -> int:
        """Number of observed frames assigned to this pattern."""
        return len(self.structure_indices)


@dataclass(frozen=True)
class RouteMaskSupport:
    """Support retained and lost by excluding routes that use one atom."""

    retained: ContactSupport
    lost: ContactSupport


@dataclass(frozen=True)
class RouteFamilySupport:
    """Route coexistence and masks on the family's common observation axis."""

    any_route: ContactSupport
    exactly_one_route: ContactSupport
    multiple_routes: ContactSupport
    patterns: tuple[ActiveRoutePattern, ...]
    masks: dict[int, RouteMaskSupport]


@dataclass(frozen=True)
class RouteFamilyChange:
    """Changes in joint route availability and sensitivity to each mask."""

    any_route: RouteSupportChange
    multiple_routes: RouteSupportChange
    mask_loss: dict[int, RouteSupportChange]


@dataclass(frozen=True)
class RouteFamilyComparison:
    """A fixed route family compared across the declared conditions."""

    definition: RouteFamily
    ensembles: dict[str, RouteFamilySupport]
    changes: dict[str, RouteFamilyChange]


@dataclass(frozen=True)
class EnsembleRouteComparison:
    """Fixed reference routes and their weighted geometric support by condition."""

    reference: ReceptorContext
    routes: dict[str, tuple[int, ...]]
    contact_definition: str
    ensembles: dict[str, EnsembleRouteSupport]
    baseline: str | None
    changes: dict[str, dict[str, RouteSupportChange]]
    route_families: dict[str, RouteFamilyComparison] = field(default_factory=dict)


# Every finite float is an integer multiple of the smallest positive float.
# Count in those units so one pass suffices even with very uneven weights.
_WEIGHT_SCALE = ulp(0.0).as_integer_ratio()[1]


def _weight_units(weight: float) -> int:
    numerator, denominator = weight.as_integer_ratio()
    return numerator * (_WEIGHT_SCALE // denominator)


def _fraction(part, total):
    """Reserve zero and one for exact absence and complete weight."""
    if not total:
        return None
    value = part / total
    if value == 1 and part < total:
        return nextafter(1.0, 0.0)
    if value == 0 and part:
        return nextafter(0.0, 1.0)
    return value


@dataclass
class _Counts:
    observed_frames: int = 0
    supporting_frames: int = 0
    observed_weight: int = 0
    supporting_weight: int = 0

    def observe(self, weight, present):
        self.observed_frames += 1
        self.observed_weight += weight
        if present:
            self.supporting_frames += 1
            self.supporting_weight += weight

    def summarize(self, total):
        observed, supported = self.observed_weight, self.supporting_weight
        coverage = _fraction(observed, total)
        conditional = _fraction(supported, observed)
        limits = (
            (
                _fraction(supported, total),
                _fraction(supported + total - observed, total),
            )
            if total
            else None
        )
        return ContactSupport(
            self.observed_frames,
            self.supporting_frames,
            observed / _WEIGHT_SCALE,
            supported / _WEIGHT_SCALE,
            coverage,
            conditional,
            limits,
        )


@dataclass(frozen=True)
class _PreparedFamily:
    definition: RouteFamily
    nodes: set[int]
    blocked_routes: dict[int, set[str]]


def _prepare_families(families, paths, size):
    prepared = {}
    for label, family in families.items():
        if not isinstance(label, str) or not label.strip():
            raise ValueError("route family labels must be nonempty strings")
        names = tuple(family.route_labels)
        if (
            isinstance(family.route_labels, str)
            or not names
            or len(set(names)) != len(names)
            or set(names) - paths.keys()
        ):
            raise ValueError("a family needs one or more distinct named routes")
        members = {paths[name] for name in names}
        if len(members) != len(names):
            raise ValueError("paths in a family must be distinct")
        if len({(atoms[0], atoms[-1]) for atoms in members}) != 1:
            raise ValueError("family routes must have the same ordered endpoints")
        masks = tuple(family.mask_atoms)
        if masks:
            masks = _atoms(masks, "family mask atoms", size)
        blocked = {
            atom: {name for name in names if atom in paths[name][1:-1]}
            for atom in masks
        }
        if any(not candidates for candidates in blocked.values()):
            raise ValueError("family masks must identify internal route atoms")
        prepared[label] = _PreparedFamily(
            RouteFamily(names, masks), set().union(*members), blocked
        )
    return prepared


class _FamilyCounts:
    def __init__(self, family):
        self.family = family
        self.any_route = _Counts()
        self.single_route = _Counts()
        self.multiple_routes = _Counts()
        self.patterns = defaultdict(list)
        self.masks = {atom: (_Counts(), _Counts()) for atom in family.blocked_routes}

    def observe(self, index, observed, active, weight):
        if not self.family.nodes <= observed:
            return
        pattern = tuple(
            label for label in self.family.definition.route_labels if label in active
        )
        self.any_route.observe(weight, bool(pattern))
        self.single_route.observe(weight, len(pattern) == 1)
        self.multiple_routes.observe(weight, len(pattern) > 1)
        self.patterns[pattern].append(index)
        present = set(pattern)
        for atom, (retained, lost) in self.masks.items():
            survives = bool(present - self.family.blocked_routes[atom])
            retained.observe(weight, survives)
            lost.observe(weight, bool(pattern) and not survives)

    def summarize(self, total, weights):
        return RouteFamilySupport(
            self.any_route.summarize(total),
            self.single_route.summarize(total),
            self.multiple_routes.summarize(total),
            tuple(
                ActiveRoutePattern(
                    label, tuple(indices), fsum(weights[index] for index in indices)
                )
                for label, indices in sorted(self.patterns.items())
            ),
            {
                atom: RouteMaskSupport(retained.summarize(total), lost.summarize(total))
                for atom, (retained, lost) in self.masks.items()
            },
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


def _measure_ensemble(
    ensemble, reference, routes, route_edges, needed_nodes, edges, families
):
    native, aligned = _aligned_axis(ensemble, reference)
    correspondence = dict(zip(native, aligned, strict=True))
    size = len(ensemble.receptor.atom_groups)
    weights, total = {}, 0
    route_counts = {label: _Counts() for label in routes}
    edge_counts = {pair: _Counts() for pair in edges}
    family_counts = {label: _FamilyCounts(family) for label, family in families.items()}
    node_weights = dict.fromkeys(needed_nodes, 0)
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
        weights[index] = float(weight)
        weight = _weight_units(weights[index])
        total += weight
        observed, contacts = _frame_contacts(frame, correspondence, size)
        for atom in needed_nodes & observed:
            node_weights[atom] += weight
        for pair, counts in edge_counts.items():
            if pair[0] in observed and pair[1] in observed:
                counts.observe(weight, pair in contacts)
        active = set()
        for label, nodes in routes.items():
            if all(atom in observed for atom in nodes):
                supported = route_edges[label] <= contacts
                route_counts[label].observe(weight, supported)
                if supported:
                    active.add(label)
        for counts in family_counts.values():
            counts.observe(index, observed, active, weight)
    try:
        total_weight = total / _WEIGHT_SCALE
    except OverflowError as exc:
        raise ValueError("ensemble total weight must be finite") from exc
    support = EnsembleRouteSupport(
        ensemble.receptor,
        dict(zip(aligned, native, strict=True)),
        weights,
        total_weight,
        ensemble.weight_provenance,
        {label: counts.summarize(total) for label, counts in route_counts.items()},
        tuple(
            RouteEdgeSupport(pair, counts.summarize(total))
            for pair, counts in edge_counts.items()
        ),
        {atom: _fraction(value, total) for atom, value in node_weights.items()},
    )
    return support, {
        label: counts.summarize(total, weights)
        for label, counts in family_counts.items()
    }


def _support_difference(left, right, *, abs_tol=0.0):
    # Exact absence and complete coverage carry categorical meaning.
    if left in (-1, 0, 1) or right in (-1, 0, 1):
        return left - right
    # Scaling input floats and rounding the final ratios can each cost a bit.
    if isclose(left, right, rel_tol=2 * ulp(1.0), abs_tol=abs_tol):
        return 0.0
    return left - right


def _compare_support(current, baseline):
    conditional = None
    if (
        current.support_in_observed is not None
        and baseline.support_in_observed is not None
    ):
        conditional = _support_difference(
            current.support_in_observed, baseline.support_in_observed
        )
    if current.support_bounds is None or baseline.support_bounds is None:
        return RouteSupportChange(conditional, None, "unavailable")
    low = _support_difference(current.support_bounds[0], baseline.support_bounds[1])
    high = _support_difference(current.support_bounds[1], baseline.support_bounds[0])
    if low > 0:
        direction = "increased"
    elif high < 0:
        direction = "decreased"
    elif (
        low == high == 0
        and current.support_bounds[0] == current.support_bounds[1]
        and baseline.support_bounds[0] == baseline.support_bounds[1]
    ):
        direction = "unchanged"
    else:
        direction = "unresolved"
    return RouteSupportChange(conditional, (low, high), direction)


def _compare_family(current, baseline):
    return RouteFamilyChange(
        _compare_support(current.any_route, baseline.any_route),
        _compare_support(current.multiple_routes, baseline.multiple_routes),
        {
            atom: _compare_support(mask.lost, baseline.masks[atom].lost)
            for atom, mask in current.masks.items()
        },
    )


def compare_ensemble_routes(
    ensembles: Mapping[str, RouteContactEnsemble],
    *,
    reference: ReceptorContext,
    routes: Mapping[str, Iterable[int]],
    baseline: str | None = None,
    route_families: Mapping[str, RouteFamily] | None = None,
) -> EnsembleRouteComparison:
    """Compare simultaneous contact support of fixed routes across conditions.

    Define each loopless route as ordered atom indices on the reference
    axis, one node per residue. Sets and mappings cannot define a path.
    Supply each condition's original node axis, its partial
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

    Optionally group routes with the same ordered endpoints. A single direct
    edge can form a family for comparison with its longer routes.
    Evaluate their simultaneous support only where the whole family is
    observed. A mask excludes paths using one nominated intermediate.
    Retained and lost support describe the surviving supplied paths on the
    same frames and weights.
    """
    for values, name in ((ensembles, "ensembles"), (routes, "routes")):
        if not values or any(
            not isinstance(label, str) or not label.strip() for label in values
        ):
            raise ValueError(f"supply {name} with nonempty labels")
    if baseline is not None and baseline not in ensembles:
        raise ValueError("the baseline must identify a declared ensemble")
    paths = {
        label: _atoms(
            _sequence(atoms, f"route {label!r}"),
            f"route {label!r}",
            len(reference.atom_groups),
        )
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
    families = _prepare_families(
        route_families or {}, paths, len(reference.atom_groups)
    )
    measures = {
        label: _measure_ensemble(
            ensemble, reference, paths, route_edges, nodes, edges, families
        )
        for label, ensemble in ensembles.items()
    }
    evidence = {label: support for label, (support, _) in measures.items()}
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
    family_comparisons = {}
    for name, family in families.items():
        support = {label: rows[name] for label, (_, rows) in measures.items()}
        comparisons = {
            label: _compare_family(row, support[baseline])
            for label, row in support.items()
            if baseline is not None and label != baseline
        }
        family_comparisons[name] = RouteFamilyComparison(
            family.definition, support, comparisons
        )
    return EnsembleRouteComparison(
        reference,
        paths,
        definitions.pop(),
        evidence,
        baseline,
        changes,
        family_comparisons,
    )
