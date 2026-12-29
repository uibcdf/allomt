"""Compare contact-supported allosteric communication hypotheses."""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from itertools import combinations, islice, pairwise
from math import fsum, isclose, isfinite, isnan, log
from numbers import Real
from statistics import median

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import NETWORK, WISP
from .functional_modulation import _finite
from .site_assessment import ReceptorContext, _atoms, _index, _project

_START, _END = -1, -2


class _EndpointOverlapError(ValueError):
    """The projected source and receiver selections overlap."""


@dataclass(frozen=True)
class CommunicationModel:
    """Contact pairs in original atom indices and correlations in node order.

    Supply real numerical correlations at each contact in both directions.
    Paired NaNs indicate an undefined value. Boolean masks and text are invalid.
    """

    receptor: ReceptorContext
    node_atoms: Sequence[int]
    contacts: Sequence[tuple[int, int]]
    correlations: Sequence[Sequence[float]]
    provenance: str
    reference_atoms: Sequence[int] | None = None


@dataclass(frozen=True)
class RouteStep:
    """Evidence for one contact on a route, in reference atom indices."""

    atoms: tuple[int, int]
    correlation: float | None
    cost: float | None
    status: str


@dataclass(frozen=True)
class RouteEvidence:
    """A route evaluated in one configuration, including steps outside the graph."""

    configuration: str
    rank: int | None
    cost: float | None
    steps: tuple[RouteStep, ...]


@dataclass(frozen=True)
class CommunicationRoute:
    """One ordered residue route and its evidence across configurations."""

    atoms: tuple[int, ...]
    groups: tuple[int, ...]
    evidence: tuple[RouteEvidence, ...]

    @property
    def supported_in(self) -> tuple[str, ...]:
        """Configuration labels where every step is an eligible contact."""
        return tuple(row.configuration for row in self.evidence if row.cost is not None)


@dataclass(frozen=True)
class CommunicationConfiguration:
    """Model identity, reference-to-model atom correspondence and ranked paths."""

    label: str
    receptor: ReceptorContext
    atom_map: tuple[tuple[int, int], ...]
    provenance: str
    paths: tuple[tuple[int, ...], ...]


@dataclass(frozen=True)
class PerturbationOutcome:
    """The leading route before and after masking one interior node."""

    configuration: str
    before_path: tuple[int, ...]
    before_cost: float
    after_path: tuple[int, ...] | None
    after_cost: float | None


@dataclass(frozen=True)
class RoutePerturbation:
    """A route-specific residue and its modeled removal consequences."""

    atom: int
    group: int
    disrupted_route: tuple[int, ...]
    alternative_route: tuple[int, ...] | None
    outcomes: tuple[PerturbationOutcome, ...]


@dataclass(frozen=True)
class CommunicationAnalysis(CitedResult):
    """Candidate routes, model sensitivity and perturbation hypotheses."""

    receptor: ReceptorContext
    site_id: str
    site_atoms: tuple[int, ...]
    functional_atoms: tuple[int, ...]
    source_nodes: tuple[int, ...]
    receiver_nodes: tuple[int, ...]
    unmapped_site_atoms: tuple[int, ...]
    unmapped_functional_atoms: tuple[int, ...]
    configurations: tuple[CommunicationConfiguration, ...]
    routes: tuple[CommunicationRoute, ...]
    perturbations: tuple[RoutePerturbation, ...]
    max_paths: int
    min_abs_correlation: float


def _check_residue_axis(atoms, receptor):
    groups = {receptor.atom_groups[atom] for atom in atoms}
    if None in groups or len(groups) != len(atoms):
        raise ValueError(
            "each communication node must represent a distinct residue group"
        )


def _mapped_axis(model, reference):
    atoms = _atoms(
        _sequence(model.node_atoms, "model node atoms"),
        "model node atoms",
        len(model.receptor.atom_groups),
    )
    if model.reference_atoms is None:
        if model.receptor != reference:
            raise ValueError(
                "each different receptor must supply a reference atom correspondence"
            )
        return atoms, atoms
    aligned = _atoms(
        _sequence(model.reference_atoms, "reference node atoms"),
        "reference node atoms",
        len(reference.atom_groups),
    )
    if len(aligned) != len(atoms):
        raise ValueError("reference node atoms must match the model node axis length")
    return atoms, aligned


def _aligned_axis(model, reference):
    atoms, aligned = _mapped_axis(model, reference)
    _check_residue_axis(atoms, model.receptor)
    _check_residue_axis(aligned, reference)
    return atoms, aligned


def _correlation_threshold(value):
    threshold = _finite(value, "min_abs_correlation")
    if not 0.0 <= threshold <= 1.0:
        raise ValueError("min_abs_correlation must be between zero and one")
    return threshold


def _contact_step(atoms, forward, reverse, threshold):
    if any(isinstance(x, bool) or not isinstance(x, Real) for x in (forward, reverse)):
        raise ValueError("contact correlations must be real numbers")
    left, right = float(forward), float(reverse)
    if isnan(left) and isnan(right):
        return RouteStep(atoms, None, None, "undefined_correlation")
    if (
        not isfinite(left)
        or not isfinite(right)
        or abs(left) > 1.0 + 1e-12
        or abs(right) > 1.0 + 1e-12
        or not isclose(left, right, rel_tol=0.0, abs_tol=1e-12)
    ):
        raise ValueError(
            "contact correlations must be symmetric and lie within [-1, 1]"
        )
    correlation = max(-1.0, min(1.0, (left + right) / 2))
    if correlation == 0.0 or abs(correlation) < threshold:
        return RouteStep(atoms, correlation, None, "below_threshold")
    return RouteStep(atoms, correlation, -log(abs(correlation)), "eligible")


def _contacts(model, atoms, aligned, threshold):
    matrix = model.correlations
    if len(matrix) != len(atoms) or any(len(row) != len(atoms) for row in matrix):
        raise ValueError("correlations must be square on the model node axis")
    positions = {atom: index for index, atom in enumerate(atoms)}
    contacts = {}
    for left, right in model.contacts:
        left = _index(left, "contact atom")
        right = _index(right, "contact atom")
        if left == right or left not in positions or right not in positions:
            raise ValueError("contact pairs must connect distinct model node atoms")
        i, j = positions[left], positions[right]
        key = tuple(sorted((aligned[i], aligned[j])))
        contacts[key] = _contact_step(key, matrix[i][j], matrix[j][i], threshold)
    return contacts


def _graph(atoms, contacts, sources, receivers, backend):
    graph = backend.DiGraph()
    graph.add_nodes_from((*sorted(atoms), _START, _END))
    for atom in sorted(sources):
        graph.add_edge(_START, atom, cost=0.0)
    for atom in sorted(receivers):
        graph.add_edge(atom, _END, cost=0.0)
    for (left, right), step in sorted(contacts.items()):
        if step.cost is None:
            continue
        for start, end in ((left, right), (right, left)):
            if start not in receivers and end not in sources:
                graph.add_edge(start, end, cost=step.cost)
    return graph


def _paths(graph, backend, limit):
    try:
        paths = backend.shortest_simple_paths(graph, _START, _END, weight="cost")
        return tuple(tuple(path[1:-1]) for path in islice(paths, limit))
    except backend.NetworkXNoPath:
        return ()


def _steps(path, contacts):
    steps = []
    for left, right in pairwise(path):
        edge = contacts.get(tuple(sorted((left, right))))
        if edge is None:
            steps.append(RouteStep((left, right), None, None, "missing_contact"))
        else:
            steps.append(
                RouteStep((left, right), edge.correlation, edge.cost, edge.status)
            )
    return tuple(steps)


def _cost(steps):
    if any(step.cost is None for step in steps):
        return None
    return fsum(step.cost for step in steps)


def _routes(configurations, contacts, reference):
    ranks = {
        config.label: {path: rank for rank, path in enumerate(config.paths, 1)}
        for config in configurations
    }
    candidates = sorted({path for config in configurations for path in config.paths})
    routes = []
    for path in candidates:
        evidence = []
        for label, index in ranks.items():
            steps = _steps(path, contacts[label])
            evidence.append(RouteEvidence(label, index.get(path), _cost(steps), steps))
        groups = tuple(reference.atom_groups[atom] for atom in path)
        routes.append(CommunicationRoute(path, groups, tuple(evidence)))

    def priority(route):
        costs = [row.cost for row in route.evidence if row.cost is not None]
        ranked = sum(row.rank is not None for row in route.evidence)
        return (-len(costs), -ranked, median(costs), route.atoms)

    return tuple(sorted(routes, key=priority))


def _mask(atom, route, alternative, configurations, graphs, contacts, backend, across):
    covered = (
        {config.label for config in configurations if config.paths}
        if across
        else set(route.supported_in).intersection(alternative.supported_in)
    )
    outcomes = []
    for config in configurations:
        if config.label not in covered:
            continue
        graph = graphs[config.label].copy()
        graph.remove_node(atom)
        survivors = _paths(graph, backend, 1)
        before = config.paths[0]
        after = survivors[0] if survivors else None
        edges = contacts[config.label]
        outcomes.append(
            PerturbationOutcome(
                config.label,
                before,
                _cost(_steps(before, edges)),
                after,
                _cost(_steps(after, edges)) if after is not None else None,
            )
        )
    group = route.groups[route.atoms.index(atom)]
    return RoutePerturbation(
        atom,
        group,
        route.atoms,
        alternative.atoms if alternative else None,
        tuple(outcomes),
    )


def _perturbations(routes, configurations, graphs, contacts, backend, across):
    for first, second in combinations(routes, 2):
        if not across and not set(first.supported_in).intersection(second.supported_in):
            continue
        proposals = []
        for route, alternative in ((first, second), (second, first)):
            unique = next(
                (atom for atom in route.atoms[1:-1] if atom not in alternative.atoms),
                None,
            )
            if unique is not None:
                proposals.append(
                    _mask(
                        unique,
                        route,
                        alternative,
                        configurations,
                        graphs,
                        contacts,
                        backend,
                        across,
                    )
                )
        if proposals:
            return tuple(proposals)
    if across:
        route = next((route for route in routes if len(route.atoms) > 2), None)
        if route is not None:
            return (
                _mask(
                    route.atoms[1],
                    route,
                    None,
                    configurations,
                    graphs,
                    contacts,
                    backend,
                    across,
                ),
            )
    return ()


def compare_communication_routes(
    models: Mapping[str, CommunicationModel],
    *,
    reference: ReceptorContext,
    site_id: str,
    site_atoms: Iterable[int],
    functional_atoms: Iterable[int],
    graph_backend,
    max_paths: int = 5,
    min_abs_correlation: float = 0.0,
    mask_across_configurations: bool = False,
) -> CommunicationAnalysis:
    """Find contact-supported routes on comparable residue networks.

    Pass the NetworkX module as ``graph_backend``. Use one representative
    atom per original residue group. Model axes must map to the same set of
    reference nodes. Site and functional atoms project to those nodes by
    exact identity or original group. Route endpoints cannot be internal nodes.

    Edges use contact correlations with costs ``-log(abs(correlation))``.
    Keep up to ``max_paths`` loopless paths per configuration, then evaluate
    their union in every configuration. The signs and reasons a step was
    excluded remain visible. Rank is position in the retained list.

    Route-specific perturbations mask an exclusive interior node on either
    of the first co-supported alternatives. Set ``mask_across_configurations``
    to compare the same masks wherever a baseline path exists, including
    configurations with different leading routes. The first interior node of
    a retained route is used when no route pair yields an exclusive node.
    The masked graph reports the leading surviving path or disconnection.
    """
    if not models or any(
        not isinstance(label, str) or not label.strip() for label in models
    ):
        raise ValueError(
            "supply at least one model with a nonempty configuration label"
        )
    if not isinstance(site_id, str) or not site_id.strip():
        raise ValueError("site_id must be a nonempty string")
    limit = _index(max_paths, "max_paths")
    if not limit:
        raise ValueError("max_paths must be positive")
    min_abs_correlation = _correlation_threshold(min_abs_correlation)

    groups = reference.atom_groups
    site = _atoms(site_atoms, "site_atoms", len(groups))
    functional = _atoms(functional_atoms, "functional_atoms", len(groups))
    axes = {label: _aligned_axis(model, reference) for label, model in models.items()}
    nodes = tuple(sorted(next(iter(axes.values()))[1]))
    if any(set(aligned) != set(nodes) for _, aligned in axes.values()):
        raise ValueError("all models must cover the same aligned reference nodes")
    site_rows, unmapped_site = _project(site, nodes, groups)
    functional_rows, unmapped_functional = _project(functional, nodes, groups)
    sources = tuple(nodes[row] for row in site_rows)
    receivers = tuple(nodes[row] for row in functional_rows)
    if set(sources).intersection(receivers):
        raise _EndpointOverlapError(
            "site and functional nodes must be disjoint after projection"
        )

    contacts, graphs, configurations = {}, {}, []
    for label, model in models.items():
        if not isinstance(model.provenance, str) or not model.provenance.strip():
            raise ValueError(f"configuration {label!r} must record its provenance")
        atoms, aligned = axes[label]
        contacts[label] = _contacts(model, atoms, aligned, min_abs_correlation)
        graphs[label] = _graph(
            nodes, contacts[label], set(sources), set(receivers), graph_backend
        )
        configurations.append(
            CommunicationConfiguration(
                label,
                model.receptor,
                tuple(sorted(zip(aligned, atoms, strict=True))),
                model.provenance,
                _paths(graphs[label], graph_backend, limit),
            )
        )
    configurations = tuple(configurations)
    routes = _routes(configurations, contacts, reference)
    criteria = [
        (NETWORK, "contact network weighted by negative log absolute correlation")
    ]
    if limit > 1:
        criteria.append((WISP, "alternative paths on a filtered correlation network"))
    return CommunicationAnalysis(
        reference,
        site_id,
        site,
        functional,
        sources,
        receivers,
        unmapped_site,
        unmapped_functional,
        configurations,
        routes,
        _perturbations(
            routes,
            configurations,
            graphs,
            contacts,
            graph_backend,
            mask_across_configurations,
        ),
        limit,
        min_abs_correlation,
        attribution=record(
            "compare_communication_routes", *criteria, graph_backend=graph_backend
        ),
    )
