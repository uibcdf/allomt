"""Derive contact-connected, functionally disjoint selections from candidate pockets."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass

from .design_workflow import DesignCandidate
from .site_assessment import ReceptorContext, _atoms, _groups, _index


@dataclass(frozen=True)
class ResidueContacts:
    """Provider contacts on the prepared receptor's original group indices."""

    receptor: ReceptorContext
    covered_groups: Iterable[int]
    pairs: Iterable[tuple[int, int]]
    provenance: str


@dataclass(frozen=True)
class PocketFootprints:
    """A detected pocket and the accounting for its distal selections."""

    parent: DesignCandidate
    removed_functional_atoms: tuple[int, ...]
    atoms_without_contact_coverage: tuple[int, ...]
    discarded_components: tuple[tuple[int, ...], ...]
    footprints: tuple[DesignCandidate, ...]


@dataclass(frozen=True)
class DistalFootprints:
    """Derived site selections and their links to original detected pockets."""

    receptor: ReceptorContext
    functional_atoms: tuple[int, ...]
    functional_groups: tuple[int, ...]
    minimum_groups: int
    contact_provenance: str
    pockets: tuple[PocketFootprints, ...]

    @property
    def sites(self) -> dict[str, tuple[int, ...]]:
        """Return the unique derived atom selections for assessment or handoff."""
        return {
            site.site_id: site.atoms
            for pocket in self.pockets
            for site in pocket.footprints
        }


def _contact_graph(contacts, backend):
    groups = tuple(_index(group, "covered_groups") for group in contacts.covered_groups)
    coverage = set(groups)
    if len(coverage) != len(groups) or coverage - set(contacts.receptor.atom_groups):
        raise ValueError(
            "contact coverage must contain distinct groups on the receptor"
        )
    graph = backend.Graph()
    graph.add_nodes_from(groups)
    for first, second in contacts.pairs:
        first = _index(first, "contact group")
        second = _index(second, "contact group")
        if first not in coverage or second not in coverage:
            raise ValueError(
                "every contact endpoint must be covered by the contact map"
            )
        graph.add_edge(first, second)
    return graph


def _project_pocket(
    parent, functional, functional_groups, graph, backend, minimum, groups, seen
):
    removed, uncovered, eligible = [], [], []
    for atom in parent.atoms:
        group = groups[atom]
        if atom in functional or group in functional_groups:
            removed.append(atom)
        elif group not in graph:
            uncovered.append(atom)
        else:
            eligible.append(atom)

    # Connections use only retained residues of this parent pocket.
    components = sorted(
        tuple(sorted(component))
        for component in backend.connected_components(
            graph.subgraph(_groups(eligible, groups))
        )
    )
    kept, discarded = [], []
    for index, component in enumerate(components, start=1):
        if len(component) < minimum:
            discarded.append(component)
            continue
        membership = set(component)
        atoms = tuple(atom for atom in eligible if groups[atom] in membership)
        site = seen.setdefault(
            frozenset(atoms),
            DesignCandidate(f"{parent.site_id}/{index}", atoms, component),
        )
        kept.append(site)
    return PocketFootprints(
        parent, tuple(removed), tuple(uncovered), tuple(discarded), tuple(kept)
    )


def extract_distal_footprints(
    contacts: ResidueContacts,
    *,
    sites: Mapping[str, Iterable[int]],
    functional_atoms: Iterable[int],
    graph_backend,
    minimum_groups: int = 1,
) -> DistalFootprints:
    """Extract connected distal portions of candidate pockets on one receptor.

    Supply provider-generated contacts on original group indices and the group
    selection covered by that calculation. Use NetworkX as the graph backend.
    For each pocket remove the declared functional atoms and every atom in
    their groups. Form components on the remaining covered pocket groups,
    without paths through other receptor groups. An isolated covered residue
    forms its own component. Record atoms without contact coverage and each
    component below the explicit minimum.

    Keep only originally selected atoms in the derived selections. Use the
    first parent and its component number as the identifier for repeated
    identical atom selections. Every parent retains links to its footprints.
    The result describes a derived region for allosteric assessment. Geometry
    scores from the original detector belong to the unchanged parent pockets.
    """
    minimum = _index(minimum_groups, "minimum_groups")
    if minimum == 0:
        raise ValueError("minimum_groups must be positive")
    if not isinstance(contacts.provenance, str) or not contacts.provenance.strip():
        raise ValueError("contact provenance must be a nonempty string")
    receptor = contacts.receptor
    groups = receptor.atom_groups
    size = len(groups)
    functional = _atoms(functional_atoms, "functional_atoms", size)
    functional_groups = _groups(functional, groups)
    graph = _contact_graph(contacts, graph_backend)
    seen = {}
    pockets = []
    for label, selection in sites.items():
        if not isinstance(label, str) or not label.strip():
            raise ValueError("candidate site IDs must be nonempty strings")
        atoms = _atoms(selection, f"site {label!r}", size)
        parent = DesignCandidate(label, atoms, tuple(sorted(_groups(atoms, groups))))
        pockets.append(
            _project_pocket(
                parent,
                set(functional),
                functional_groups,
                graph,
                graph_backend,
                minimum,
                groups,
                seen,
            )
        )
    return DistalFootprints(
        receptor,
        functional,
        tuple(sorted(functional_groups)),
        minimum,
        contacts.provenance,
        tuple(pockets),
    )
