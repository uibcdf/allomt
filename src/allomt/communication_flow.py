"""Measure pair-specific current through a contact-supported residue network."""

from dataclasses import dataclass
from math import fsum, isfinite

from ._ackredit import CitedResult, record
from ._references import CURRENT_FLOW
from .communication import (
    CommunicationModel,
    RouteStep,
    _aligned_axis,
    _contacts,
    _correlation_threshold,
)
from .functional_modulation import _text
from .site_assessment import ReceptorContext, _atoms

_Pair = tuple[int, int]


@dataclass(frozen=True)
class CommunicationFlow(CitedResult):
    """Unit-current magnitudes for one pair of reference representatives.

    The atom map goes from reference to model. Contacts retain the original
    signs and eligibility, including edges outside the source component.
    Each entry of ``currents`` corresponds to one contact. An unassessed edge
    has entry None. A disconnected pair has no current vector.
    """

    receptor: ReceptorContext
    model_receptor: ReceptorContext
    atom_map: tuple[_Pair, ...]
    provenance: str
    source_atom: int
    target_atom: int
    min_abs_correlation: float
    contacts: tuple[RouteStep, ...]
    source_component: tuple[int, ...]
    currents: tuple[float | None, ...] | None
    max_balance_error: float | None

    @property
    def connected(self) -> bool:
        """Whether the eligible network connects the requested pair."""
        return self.target_atom in self.source_component

    @property
    def edge_currents(self) -> dict[_Pair, float] | None:
        """Absolute current for each assessed edge in reference atom order."""
        if self.currents is None:
            return None
        return {
            edge.atoms: value
            for edge, value in zip(self.contacts, self.currents, strict=True)
            if value is not None
        }

    @property
    def intermediate_currents(self) -> dict[int, float] | None:
        """Half the incident absolute current per intermediate, including zeros."""
        edges = self.edge_currents
        if edges is None:
            return None
        incident = {atom: [] for atom in self.source_component}
        for (left, right), current in edges.items():
            incident[left].append(current)
            incident[right].append(current)
        return {
            atom: fsum(values) / 2
            for atom, values in incident.items()
            if atom not in (self.source_atom, self.target_atom)
        }


def _solve(component, conductances, source, target, backend):
    # Ground the target. Uniform rescaling preserves unit currents even
    # when all magnitudes are too small for unscaled finite potentials.
    nodes = tuple(atom for atom in component if atom != target)
    index = {atom: i for i, atom in enumerate(nodes)}
    scale = max(conductances.values())
    matrix = backend.zeros((len(nodes), len(nodes)))
    rhs = backend.zeros(len(nodes))
    rhs[index[source]] = 1.0
    for (left, right), weight in conductances.items():
        for atom, other in ((left, right), (right, left)):
            if atom != target:
                matrix[index[atom], index[atom]] += weight / scale
                if other != target:
                    matrix[index[atom], index[other]] -= weight / scale
    solution = backend.linalg.solve(matrix, rhs)
    potential = dict(zip(nodes, map(float, solution), strict=True))
    potential[target] = 0.0
    balance = {atom: [] for atom in component}
    magnitudes = {}
    for (left, right), weight in conductances.items():
        current = (weight / scale) * (potential[left] - potential[right])
        if not isfinite(current):
            raise ArithmeticError("nonfinite contact current")
        balance[left].append(current)
        balance[right].append(-current)
        magnitudes[left, right] = abs(current)
    balance[source].append(-1.0)
    balance[target].append(1.0)
    error = max(abs(fsum(values)) for values in balance.values())
    if error > 1e-9:
        raise ArithmeticError("contact currents do not conserve unit injection")
    return magnitudes, error


def assess_communication_flow(
    model: CommunicationModel,
    *,
    reference: ReceptorContext,
    source_atom: int,
    target_atom: int,
    graph_backend,
    array_backend,
    min_abs_correlation: float = 0.0,
) -> CommunicationFlow:
    """Distribute one unit between two explicit reference node atoms.

    Pass NetworkX as ``graph_backend`` and NumPy as ``array_backend``.
    Each eligible undirected contact conducts in proportion to its absolute
    correlation (Botello-Smith and Luo, 2019, Eq. 2). The dense grounded
    solve uses only the source component and requires quadratic storage.
    A disconnected pair returns no currents. A solve with nonfinite currents
    or a node imbalance over 1e-9 raises ArithmeticError.

    Compare candidate intermediates within this model. Current carries
    neither temporal direction nor a sign of functional modulation.
    """
    if not isinstance(reference, ReceptorContext):
        raise TypeError("supply a reference ReceptorContext")
    if not isinstance(model, CommunicationModel) or not isinstance(
        model.receptor, ReceptorContext
    ):
        raise TypeError("supply a CommunicationModel with a ReceptorContext")
    _text(model.provenance, "model provenance")
    threshold = _correlation_threshold(min_abs_correlation)
    atoms, aligned = _aligned_axis(model, reference)
    source, target = _atoms(
        (source_atom, target_atom), "flow endpoints", len(reference.atom_groups)
    )
    if source not in aligned or target not in aligned:
        raise ValueError("flow endpoints must be mapped reference node atoms")

    steps = _contacts(model, atoms, aligned, threshold)
    contacts = tuple(steps[pair] for pair in sorted(steps))
    conductances = {
        edge.atoms: abs(edge.correlation)
        for edge in contacts
        if edge.status == "eligible"
    }
    graph = graph_backend.Graph()
    graph.add_nodes_from(aligned)
    graph.add_edges_from(conductances)
    reachable = graph_backend.node_connected_component(graph, source)
    component = tuple(sorted(reachable))
    currents = error = None
    criterion = "absolute contact correlations as conductances"
    if target in reachable:
        weights = {pair: w for pair, w in conductances.items() if pair[0] in reachable}
        magnitudes, error = _solve(component, weights, source, target, array_backend)
        currents = tuple(magnitudes.get(edge.atoms) for edge in contacts)
        criterion += " and pair-specific edge currents"
    return CommunicationFlow(
        reference,
        model.receptor,
        tuple(sorted(zip(aligned, atoms, strict=True))),
        model.provenance,
        source,
        target,
        threshold,
        contacts,
        component,
        currents,
        error,
        attribution=record(
            "assess_communication_flow",
            (CURRENT_FLOW, criterion),
            graph_backend=graph_backend,
            array_backend=array_backend if currents is not None else None,
        ),
    )
