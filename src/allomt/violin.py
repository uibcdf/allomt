"""Compare contact-supported communities of motion in the violin model."""

from collections import defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from itertools import combinations
from math import fsum, isclose
from typing import Literal

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import (
    BETWEENNESS,
    GIRVAN_NEWMAN,
    KINASE_COMMUNITIES,
    MODULARITY,
    NETWORK,
    VIOLIN,
    WEIGHTED_MODULARITY,
)
from .communication import CommunicationModel, RouteStep, _contacts, _mapped_axis
from .functional_modulation import _finite, _text
from .site_assessment import ReceptorContext, _atoms

_Pair = tuple[int, int]
_Tie = Literal["first", "last"]
_DISTANCE_SCALE = 10**9


@dataclass(frozen=True)
class CommunityRemoval:
    """One edge removed after recomputing unnormalized edge betweenness."""

    atoms: _Pair
    betweenness: float
    tied_edges: int


@dataclass(frozen=True)
class CommunityLevel:
    """One split of the physical graph, scored on the original edges."""

    removed_edges: int
    communities: tuple[tuple[int, ...], ...]
    modularity: float | None


@dataclass(frozen=True)
class CommunityLink:
    """Crossing contacts and summed original betweenness between two modules."""

    community_indices: _Pair
    contacts: tuple[_Pair, ...]
    betweenness: float


@dataclass(frozen=True)
class CommunityMap:
    """Hierarchy and selected map on a common reference atom axis.

    Residue bridges require two declared representatives in the same
    connected component. Single-node groups are outside that assessment.
    """

    levels: tuple[CommunityLevel, ...]
    selected_index: int
    removals: tuple[CommunityRemoval, ...]
    links: tuple[CommunityLink, ...]
    bridging_groups: tuple[int, ...]
    unresolved_groups: tuple[int, ...]

    @property
    def selected(self) -> CommunityLevel:
        return self.levels[self.selected_index]

    @property
    def boundary_atoms(self) -> tuple[int, ...]:
        """Reference atoms incident to a crossing edge, regardless of residue role."""
        return tuple(
            sorted({i for link in self.links for edge in link.contacts for i in edge})
        )


@dataclass(frozen=True)
class CommunityChange:
    """Pairwise membership and support changes from the first map to the second."""

    comparable_pairs: int
    joined: tuple[_Pair, ...]
    separated: tuple[_Pair, ...]
    gained_support: tuple[_Pair, ...]
    lost_support: tuple[_Pair, ...]
    gained_bridges: tuple[int, ...]
    lost_bridges: tuple[int, ...]


@dataclass(frozen=True)
class ViolinConfiguration:
    """A state's reference-to-model atom map, signed contacts and both networks."""

    label: str
    receptor: ReceptorContext
    atom_map: tuple[_Pair, ...]
    provenance: str
    contacts: tuple[RouteStep, ...]
    weighted: CommunityMap
    contact_only: CommunityMap

    @property
    def against_contacts(self) -> CommunityChange:
        """Changes from the physical contact control to the correlation graph."""
        return _changes(self.contact_only, self.weighted)


@dataclass(frozen=True)
class ViolinComparison(CitedResult):
    """State maps with explicit reference atom pairs for backbone and side chain."""

    reference: ReceptorContext
    backbone_sidechains: tuple[_Pair, ...]
    min_abs_correlation: float
    tie_break: _Tie
    configurations: tuple[ViolinConfiguration, ...]

    def changes(
        self, before: str, after: str, *, contact_only: bool = False
    ) -> CommunityChange:
        """Compare two aligned configurations without matching community labels."""
        if not isinstance(contact_only, bool):
            raise TypeError("contact_only must be boolean")
        maps = {
            c.label: c.contact_only if contact_only else c.weighted
            for c in self.configurations
        }
        return _changes(maps[before], maps[after])


def _membership(level):
    return {atom: i for i, group in enumerate(level.communities) for atom in group}


def _changes(before, after):
    source, target = _membership(before.selected), _membership(after.selected)
    left, right = _membership(before.levels[0]), _membership(after.levels[0])
    joined, separated, gained, lost = [], [], [], []
    comparable = 0
    for a, b in combinations(sorted(source), 2):
        if left[a] != left[b]:
            if right[a] == right[b]:
                gained.append((a, b))
        elif right[a] != right[b]:
            lost.append((a, b))
        else:
            comparable += 1
            if source[a] == source[b] and target[a] != target[b]:
                separated.append((a, b))
            elif source[a] != source[b] and target[a] == target[b]:
                joined.append((a, b))
    new, old = set(after.bridging_groups), set(before.bridging_groups)
    return CommunityChange(
        comparable,
        tuple(joined),
        tuple(separated),
        tuple(gained),
        tuple(lost),
        tuple(sorted(new.difference(old, before.unresolved_groups))),
        tuple(sorted(old.difference(new, after.unresolved_groups))),
    )


def _groups(nodes, receptor):
    groups = defaultdict(list)
    for atom in nodes:
        group = receptor.atom_groups[atom]
        if group is None:
            raise ValueError("each node must belong to a residue group")
        groups[group].append(atom)
    return groups


def _representatives(nodes, reference, pairs):
    groups = _groups(nodes, reference)
    declared = {}
    for pair in pairs:
        atoms = _atoms(
            _sequence(pair, "backbone and side-chain atoms"),
            "representatives",
            len(reference.atom_groups),
        )
        group = reference.atom_groups[atoms[0]]
        if (
            len(atoms) != 2
            or set(atoms) != set(groups.get(group, ()))
            or group in declared
        ):
            raise ValueError(
                "declare one backbone and side-chain pair per dual-node residue"
            )
        declared[group] = atoms
    if any(len(atoms) > 1 and g not in declared for g, atoms in groups.items()):
        raise ValueError(
            "multiple nodes per residue require one explicit representative pair"
        )
    return groups, declared


def _graph(nodes, contacts, backend, *, weighted):
    graph = backend.Graph()
    graph.add_nodes_from(nodes)
    # Uniform strength scaling leaves Q unchanged and avoids underflow
    # when the backend squares the total degree of very weak graphs.
    if weighted:
        scale = max(
            (abs(step.correlation) for step in contacts if step.cost is not None),
            default=1.0,
        )
    for step in contacts:
        if weighted and step.cost is None:
            continue
        # Positive integer lengths avoid zero-cost cycles and floating path ties.
        length = max(1, round(step.cost * _DISTANCE_SCALE)) if weighted else 1
        strength = abs(step.correlation) / scale if weighted else 1.0
        graph.add_edge(*step.atoms, length=length, strength=strength)
    return graph


def _partition(components):
    return tuple(sorted(tuple(sorted(c)) for c in components))


def _hierarchy(graph, backend, tie_break):
    levels, removals = [], []
    original = {}

    def evaluate(components):
        partition = _partition(components)
        q = None
        if graph.number_of_edges():
            q = backend.community.modularity(graph, partition, weight="strength")
        levels.append(CommunityLevel(len(removals), partition, q))

    def most_central(current):
        scores = backend.edge_betweenness_centrality(
            current, normalized=False, weight="length"
        )
        scores = {tuple(sorted(edge)): value for edge, value in scores.items()}
        if not removals:
            original.update(scores)
        peak = max(scores.values())
        tied = [e for e, v in scores.items() if isclose(v, peak, rel_tol=1e-12)]
        edge = min(tied) if tie_break == "first" else max(tied)
        removals.append(CommunityRemoval(edge, scores[edge], len(tied)))
        return edge

    evaluate(backend.connected_components(graph))
    if graph.number_of_edges():
        for components in backend.community.girvan_newman(
            graph, most_valuable_edge=most_central
        ):
            evaluate(components)
    return tuple(levels), tuple(removals), original


def _community_map(graph, backend, tie_break, representatives):
    levels, removals, original = _hierarchy(graph, backend, tie_break)
    selected = 0
    if removals:
        peak = max(level.modularity for level in levels)
        selected = next(
            i for i, level in enumerate(levels) if peak - level.modularity <= 1e-12
        )
    component, membership = _membership(levels[0]), _membership(levels[selected])
    crossings = defaultdict(list)
    for a, b in sorted(original):
        i, j = membership[a], membership[b]
        if i != j:
            crossings[min(i, j), max(i, j)].append((a, b))
    links = tuple(
        CommunityLink(key, tuple(edges), fsum(original[e] for e in edges))
        for key, edges in sorted(crossings.items())
    )
    bridges, unresolved = [], []
    for group, (a, b) in sorted(representatives.items()):
        if component[a] != component[b]:
            unresolved.append(group)
        elif membership[a] != membership[b]:
            bridges.append(group)
    return CommunityMap(
        levels, selected, removals, links, tuple(bridges), tuple(unresolved)
    )


def compare_violin_communities(
    models: Mapping[str, CommunicationModel],
    *,
    reference: ReceptorContext,
    graph_backend,
    backbone_sidechains: Iterable[_Pair] = (),
    min_abs_correlation: float = 0.0,
    tie_break: _Tie = "first",
) -> ViolinComparison:
    """Compare residue communities of motion against unit contact controls.

    Pass NetworkX as graph_backend. Supply small, undirected physical
    contact networks with matched reference nodes, signed correlations
    and provenance. Use one node per group or declare both representatives
    as (backbone, side chain) in reference atom indices. Single-node groups
    cannot be assessed as split residues.

    Split by recomputed edge betweenness using negative log absolute
    correlation lengths in positive billionths. Maximize modularity using
    the original absolute correlations as strengths. The contact-only
    network uses every supplied contact with unit length and strength.
    The first or last tied edge is chosen in reference atom order. Prefer
    the coarsest partition tied for maximal modularity.

    Compare states with result.changes(before, after). A change in graph
    connectivity is reported separately from a change in community.
    Complete hierarchies can be expensive on large networks.
    """
    if not isinstance(reference, ReceptorContext):
        raise TypeError("supply a ReceptorContext")
    if not isinstance(models, Mapping) or not models:
        raise ValueError("supply at least one named communication model")
    threshold = _finite(min_abs_correlation, "min_abs_correlation")
    if not 0 <= threshold <= 1:
        raise ValueError("min_abs_correlation must be between zero and one")
    if not isinstance(tie_break, str) or tie_break not in ("first", "last"):
        raise ValueError("tie_break must be first or last")

    axes = {}
    for label, model in models.items():
        _text(label, "configuration label")
        if not isinstance(model, CommunicationModel) or not isinstance(
            model.receptor, ReceptorContext
        ):
            raise TypeError(
                "each configuration needs a CommunicationModel with a receptor"
            )
        _text(model.provenance, "model provenance")
        axes[label] = _mapped_axis(model, reference)
    nodes = tuple(sorted(next(iter(axes.values()))[1]))
    groups, representatives = _representatives(nodes, reference, backbone_sidechains)
    expected = {tuple(atoms) for atoms in groups.values()}
    prepared = {}
    for label, model in models.items():
        atoms, aligned = axes[label]
        if tuple(sorted(aligned)) != nodes:
            raise ValueError("all models must cover the same aligned reference nodes")
        mapping = dict(zip(atoms, aligned, strict=True))
        actual = _groups(atoms, model.receptor)
        if {
            tuple(sorted(mapping[a] for a in group)) for group in actual.values()
        } != expected:
            raise ValueError("reference mapping must preserve residue grouping")
        edges = _contacts(model, atoms, aligned, threshold)
        prepared[label] = tuple(edges[e] for e in sorted(edges))

    configurations = []
    controls = {}
    for label, model in models.items():
        atoms, aligned = axes[label]
        contacts = prepared[label]
        weighted = _community_map(
            _graph(nodes, contacts, graph_backend, weighted=True),
            graph_backend,
            tie_break,
            representatives,
        )
        # A fixed physical topology has the same immutable unit-weight map
        # for every perturbation in this call, including filtered contacts.
        topology = tuple(step.atoms for step in contacts)
        if topology not in controls:
            controls[topology] = _community_map(
                _graph(nodes, contacts, graph_backend, weighted=False),
                graph_backend,
                tie_break,
                representatives,
            )
        configurations.append(
            ViolinConfiguration(
                label,
                model.receptor,
                tuple(sorted(zip(aligned, atoms, strict=True))),
                model.provenance,
                contacts,
                weighted,
                controls[topology],
            )
        )

    criteria = [(VIOLIN, "community maps of contact-supported motions")]
    if representatives:
        criteria.append(
            (KINASE_COMMUNITIES, "separate backbone and side-chain representatives")
        )
    if any(c.contact_only.removals for c in configurations):
        criteria.extend(
            [
                (GIRVAN_NEWMAN, "iterative removal of high-betweenness edges"),
                (BETWEENNESS, "shortest-path edge betweenness"),
                (MODULARITY, "modularity along the split hierarchy"),
            ]
        )
    if any(c.weighted.removals for c in configurations):
        criteria.extend(
            [
                (
                    NETWORK,
                    "contact network weighted by negative log absolute correlation",
                ),
                (
                    WEIGHTED_MODULARITY,
                    "modularity with absolute correlations as strengths",
                ),
            ]
        )
    return ViolinComparison(
        reference,
        tuple(representatives.values()),
        threshold,
        tie_break,
        tuple(configurations),
        attribution=record(
            "compare_violin_communities", *criteria, graph_backend=graph_backend
        ),
    )
