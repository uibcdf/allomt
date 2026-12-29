"""Test how a local change of stiffness reorganizes communities of motion."""

from collections.abc import Callable, Iterable, Sequence
from copy import deepcopy
from dataclasses import dataclass, field
from itertools import product
from math import fsum, isclose, isfinite
from typing import Protocol

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import RESIDUE_STIFFNESS
from .communication import CommunicationModel, _check_residue_axis
from .functional_modulation import _finite, _text
from .site_assessment import ReceptorContext, _atoms, _index
from .violin import compare_violin_communities
from .violin_consensus import (
    ConsensusChange,
    ViolinConsensus,
    ViolinRun,
    assess_violin_consensus,
)

_Pair = tuple[int, int]
_BASE = "unit springs"
_GLOBAL = "all springs x2"


class _GNM(Protocol):
    """Public operations used from a prepared Gaussian network."""

    atom_indices: Sequence[int]
    contacts: Sequence[Sequence[bool]]
    last_attribution: dict

    def node_map(self) -> dict: ...
    def get_force_constant_matrix(self) -> Sequence[Sequence[float]]: ...
    def get_cross_correlations(self, *, n_modes: str) -> Sequence[Sequence[float]]: ...


@dataclass(frozen=True)
class ViolinNetwork:
    """One replicate and setting, with a factory accepting the spring keyword.

    The factory fixes the molecular system, geometry, selection, boundary,
    cutoff and engine and returns a Gaussian network with the requested law.
    """

    replicate: str
    setting: str
    build: Callable[..., _GNM]
    provenance: str


@dataclass(frozen=True)
class StiffnessEvaluation:
    """One verified spring configuration before graph tie resolution."""

    replicate: str
    setting: str
    label: str
    modified_contacts: tuple[_Pair, ...]
    max_abs_correlation_change: float
    provider_attribution: dict = field(compare=False, repr=False)
    provenance: str = ""


@dataclass(frozen=True)
class StiffnessPairEvidence:
    """Signed correlations in a matched comparison, including noncontact pairs."""

    atoms: _Pair
    replicate: str
    setting: str
    contact: bool
    before: float
    after: float

    @property
    def difference(self) -> float:
        return self.after - self.before


@dataclass(frozen=True)
class ViolinStiffnessEffect:
    """Membership change under a single-residue intervention at fixed contacts."""

    group: int
    atom: int
    factor: float
    label: str
    changes: ConsensusChange
    outside_atoms: tuple[int, ...]
    outside: ConsensusChange
    correlations: tuple[StiffnessPairEvidence, ...]


@dataclass(frozen=True)
class ViolinStiffnessScan(CitedResult):
    """Paired perturbations, controls and their original community evidence."""

    consensus: ViolinConsensus
    evaluations: tuple[StiffnessEvaluation, ...]
    effects: tuple[ViolinStiffnessEffect, ...]

    @property
    def uniform_control(self) -> ConsensusChange:
        """Changes after doubling every spring across all matched maps."""
        return self.consensus.changes(_BASE, _GLOBAL)


@dataclass(frozen=True)
class StiffnessReporterEffect:
    """A single intervention observed on the same pairs throughout the panel."""

    group: int
    atom: int
    factor: float
    label: str
    outside_atoms: tuple[int, ...]
    correlations: tuple[StiffnessPairEvidence, ...]


@dataclass(frozen=True)
class StiffnessReporterScan(CitedResult):
    """Prespecified signed responses, including zero responses and both controls."""

    reference: ReceptorContext
    evaluations: tuple[StiffnessEvaluation, ...]
    effects: tuple[StiffnessReporterEffect, ...]


def _local_spring(atom, factor):
    def scale_incident_edges(distances, atom_pairs):
        # ElastNetMT supplies source atom indices, not positions in the matrix.
        return [factor if atom in pair else 1.0 for pair in atom_pairs]

    return scale_incident_edges


def _axis(model, reference):
    atoms = _atoms(model.atom_indices, "GNM node atoms", len(reference.atom_groups))
    _check_residue_axis(atoms, reference)
    mapping = model.node_map()
    groups = tuple(reference.atom_groups[a] for a in atoms)
    if tuple(mapping["atom_index"]) != atoms or tuple(mapping["group_index"]) != groups:
        raise ValueError("GNM atom and group correspondence must match the reference")
    return atoms


def _square(matrix, size, name):
    if len(matrix) != size or any(len(row) != size for row in matrix):
        raise ValueError(f"{name} must be square on the GNM node axis")


def _verify_springs(model, atoms, target, factor):
    """Check the provider's scalar operator against the requested intervention."""
    matrix = model.get_force_constant_matrix()
    adjacency = model.contacts
    _square(matrix, len(atoms), "force constants")
    _square(adjacency, len(atoms), "contact map")
    contacts, modified = [], []
    for i, a in enumerate(atoms):
        if adjacency[i][i]:
            raise ValueError("a GNM contact cannot join a node to itself")
        for j in range(i):
            edge = tuple(sorted((atoms[j], a)))
            if adjacency[i][j] != adjacency[j][i]:
                raise ValueError("GNM contacts must be symmetric")
            weight = 0.0
            if adjacency[i][j]:
                contacts.append(edge)
                weight = factor if target is None or target in edge else 1.0
                if weight != 1.0:
                    modified.append(edge)
            if any(float(v) != -weight for v in (matrix[i][j], matrix[j][i])):
                raise ValueError("force constants disagree with the requested springs")
        diagonal = float(matrix[i][i])
        if (
            not isfinite(diagonal)
            or diagonal <= 0
            or not isclose(
                diagonal,
                -fsum(float(v) for j, v in enumerate(matrix[i]) if j != i),
                rel_tol=1e-12,
            )
        ):
            raise ValueError("expected a connected scalar GNM with zero row sums")
    return tuple(sorted(contacts)), tuple(sorted(modified))


def _correlations(model, size):
    matrix = model.get_cross_correlations(n_modes="all")
    _square(matrix, size, "correlations")
    result = tuple(tuple(float(v) for v in row) for row in matrix)
    for i, row in enumerate(result):
        if not isclose(row[i], 1.0, rel_tol=1e-12):
            raise ValueError("expected normalized GNM correlations")
        for j, value in enumerate(row):
            if (
                not isfinite(value)
                or abs(value) > 1.0 + 1e-12
                or not isclose(value, result[j][i], rel_tol=0.0, abs_tol=1e-12)
            ):
                raise ValueError("expected finite symmetric GNM correlations")
    return result


def _models(network, reference, interventions, expected_type):
    base = network.build(spring=1.0)
    if expected_type is not None and type(base) is not expected_type:
        raise TypeError("use the same GNM provider throughout the panel")
    atoms = _axis(base, reference)
    by_group = {reference.atom_groups[atom]: atom for atom in atoms}
    if any(group not in by_group for group, _ in interventions):
        raise ValueError("each target group must have a GNM representative")
    models, evaluations = {}, []
    labels = {}
    conditions = [(_BASE, None, 1.0), (_GLOBAL, None, 2.0)]
    for group, factor in interventions:
        label = f"group {group} x{factor!r}"
        labels[(group, factor)] = (by_group[group], label)
        conditions.append((label, by_group[group], factor))

    for label, target, factor in conditions:
        if label == _BASE:
            model = base
        else:
            law = factor if target is None else _local_spring(target, factor)
            model = network.build(spring=law)
            if type(model) is not type(base) or _axis(model, reference) != atoms:
                raise ValueError(
                    "perturbations must preserve the GNM provider and node order"
                )
        contacts, modified = _verify_springs(model, atoms, target, factor)
        if label != _BASE and contacts != models[_BASE].contacts:
            raise ValueError("perturbations must preserve the physical contacts")
        correlations = _correlations(model, len(atoms))
        models[label] = CommunicationModel(
            reference,
            atoms,
            contacts,
            correlations,
            f"{network.provenance}, all positive GNM modes, {label}",
        )
        original = models[_BASE].correlations
        delta = max(
            abs(row[j] - original[i][j])
            for i, row in enumerate(correlations)
            for j in range(i)
        )
        if label == _GLOBAL and delta > 1e-10:
            raise ValueError("uniform rescaling changed normalized correlations")
        evaluations.append(
            StiffnessEvaluation(
                network.replicate,
                network.setting,
                label,
                modified,
                delta,
                deepcopy(model.last_attribution),
                network.provenance,
            )
        )
    return models, evaluations, labels, type(base)


def _evidence(samples, label, pairs):
    for (replicate, setting), models in samples.items():
        original, perturbed = models[_BASE], models[label]
        position = {a: i for i, a in enumerate(original.node_atoms)}
        contacts = set(original.contacts)
        for a, b in pairs:
            i, j = position[a], position[b]
            yield StiffnessPairEvidence(
                (a, b),
                replicate,
                setting,
                (a, b) in contacts,
                original.correlations[i][j],
                perturbed.correlations[i][j],
            )


def _outside_atoms(nodes, evaluations, label):
    touched = {
        a
        for e in evaluations
        if e.label == label
        for pair in e.modified_contacts
        for a in pair
    }
    return nodes - touched


def _outside(change, atoms):
    def keep(pairs):
        return tuple((a, b) for a, b in pairs if a in atoms and b in atoms)

    # There is exactly one representative per group in this scan.
    return ConsensusChange(
        keep(change.joined),
        keep(change.separated),
        keep(change.unchanged),
        keep(change.intermittent),
        keep(change.opposed),
        keep(change.incomplete),
        (),
        (),
    )


def _inputs(networks, groups, factors):
    panel = tuple(networks)
    if not panel:
        raise ValueError("supply at least one ViolinNetwork")
    cells = set()
    for network in panel:
        if not isinstance(network, ViolinNetwork) or not callable(network.build):
            raise TypeError("each ViolinNetwork needs a callable GNM factory")
        _text(network.provenance, "GNM provenance")
        _text(network.setting, "setting")
        _text(network.replicate, "replicate")
        key = (network.replicate, network.setting)
        if key in cells:
            raise ValueError("duplicate network for a replicate and setting")
        cells.add(key)
    if len(cells) != len({r for r, _ in cells}) * len({s for _, s in cells}):
        raise ValueError("supply a complete replicate by setting panel")
    targets = tuple(
        _index(i, "target group") for i in _sequence(groups, "target groups")
    )
    scales = tuple(
        _finite(f, "spring factor") for f in _sequence(factors, "spring factors")
    )
    if not targets or len(set(targets)) != len(targets):
        raise ValueError("supply distinct target groups")
    if (
        not scales
        or len(set(scales)) != len(scales)
        or any(f <= 0 or f == 1 for f in scales)
    ):
        raise ValueError(
            "supply distinct positive factors other than the unit reference"
        )
    return panel, tuple(product(targets, scales))


def _reporters(pairs, reference):
    result = []
    for pair in _sequence(pairs, "reporter pairs"):
        atoms = _atoms(
            _sequence(pair, "reporter atoms"),
            "reporter atoms",
            len(reference.atom_groups),
        )
        if len(atoms) != 2:
            raise ValueError("each reporter requires two atoms")
        result.append(tuple(sorted(atoms)))
    if not result or len(set(result)) != len(result):
        raise ValueError("supply distinct reporter pairs")
    return tuple(result)


def _check_connected(model):
    # Positive diagonal entries alone cannot exclude separate components.
    neighbours = {a: [] for a in model.node_atoms}
    for a, b in model.contacts:
        neighbours[a].append(b)
        neighbours[b].append(a)
    pending = [model.node_atoms[0]]
    seen = set(pending)
    while pending:
        for b in neighbours[pending.pop()]:
            if b not in seen:
                seen.add(b)
                pending.append(b)
    if len(seen) != len(neighbours):
        raise ValueError("a stiffness scan needs a connected physical network")


def scan_stiffness_reporters(
    networks: Iterable[ViolinNetwork],
    *,
    reference: ReceptorContext,
    groups: Sequence[int],
    pairs: Sequence[_Pair],
    factors: Sequence[float] = (0.5, 2.0),
) -> StiffnessReporterScan:
    """Measure the signed response of fixed atom pairs to local stiffness changes.

    Use the same complete panel of connected scalar Gaussian networks and
    single-group factors as scan_violin_stiffness. Specify unordered pairs
    of reference atom indices in advance. Preserve every observation in
    network then pair order, including noncontacts and unchanged pairs.
    All cells must model the same atoms. Matrix order may differ by cell.

    Both atoms must belong to an effect's outside_atoms for a pair to
    exclude the endpoints of modified springs throughout the panel.
    The replicate field is an identifier. No sample independence, weights
    or state populations are inferred. Only the requested correlations
    and the control measurements survive each network calculation.
    """
    if not isinstance(reference, ReceptorContext):
        raise TypeError("supply a ReceptorContext")
    reporters = _reporters(pairs, reference)
    panel, interventions = _inputs(networks, groups, factors)
    provider = nodes = None
    evaluations = []
    evidence = {key: [] for key in interventions}
    for network in panel:
        models, measurements, labels, provider = _models(
            network, reference, interventions, provider
        )
        base = models[_BASE]
        current = set(base.node_atoms)
        if nodes is None:
            nodes = current
            if any(a not in nodes for pair in reporters for a in pair):
                raise ValueError("each reporter atom must be a modeled node")
        elif current != nodes:
            raise ValueError("all networks must cover the same reference atoms")
        _check_connected(base)
        evaluations.extend(measurements)
        sample = {(network.replicate, network.setting): models}
        for key, (_, label) in labels.items():
            evidence[key].extend(_evidence(sample, label, reporters))

    effects = tuple(
        StiffnessReporterEffect(
            group,
            atom,
            factor,
            label,
            tuple(sorted(_outside_atoms(nodes, evaluations, label))),
            tuple(evidence[group, factor]),
        )
        for (group, factor), (atom, label) in labels.items()
    )
    return StiffnessReporterScan(
        reference,
        tuple(evaluations),
        effects,
        attribution=record(
            "scan_stiffness_reporters",
            (RESIDUE_STIFFNESS, "scale existing springs incident on a single residue"),
            gnm_type=provider,
        ),
    )


def scan_violin_stiffness(
    networks: Iterable[ViolinNetwork],
    *,
    reference: ReceptorContext,
    groups: Sequence[int],
    graph_backend,
    factors: Sequence[float] = (0.5, 2.0),
) -> ViolinStiffnessScan:
    """Test community changes after scaling existing springs at each residue.

    Supply factories for small, connected ElastNetMT GaussianNetworkModel
    networks, one node per modeled group, in the reference atom numbering.
    Pass NetworkX as graph_backend. All other settings of a factory must
    remain fixed. Every replicate must cover every setting.

    Groups are molecule-wide group indices. Each positive, dimensionless
    factor acts on one group's incident springs at a time. Check the
    provider's force constants, unit-contact maps and a common twofold
    scale control. Compare normalized correlations from all positive modes
    under both tie orders with assess_violin_consensus.

    Outside pairs exclude all endpoints of the modified springs across
    the whole panel. Results describe model sensitivity, without assigning
    effects on binding, catalysis or mutation energetics.
    """
    if not isinstance(reference, ReceptorContext):
        raise TypeError("supply a ReceptorContext")
    panel, interventions = _inputs(networks, groups, factors)
    evaluations, runs, samples = [], [], {}
    provider = None
    labels = None
    for network in panel:
        models, measurements, current, provider = _models(
            network, reference, interventions, provider
        )
        if labels is None:
            labels = current
        elif labels != current:
            raise ValueError("target representatives must match across the panel")
        samples[network.replicate, network.setting] = models
        evaluations.extend(measurements)
        for order in ("first", "last"):
            result = compare_violin_communities(
                models,
                reference=reference,
                graph_backend=graph_backend,
                tie_break=order,
            )
            base, uniform, *local = result.configurations
            if len(base.contact_only.levels[0].communities) != 1:
                raise ValueError("a stiffness scan needs a connected physical network")
            if (
                base.weighted.selected.communities
                != uniform.weighted.selected.communities
                or base.weighted.levels[0].communities
                != uniform.weighted.levels[0].communities
            ):
                raise ValueError(
                    "uniform rescaling changed community assignment or support"
                )
            if any(c.contact_only != base.contact_only for c in (uniform, *local)):
                raise ValueError("the unit-contact control changed")
            runs.append(ViolinRun(network.replicate, network.setting, result))

    consensus = assess_violin_consensus(runs)
    nodes = {a for a, _ in runs[0].comparison.configurations[0].atom_map}
    effects = []
    for (group, factor), (atom, label) in labels.items():
        outside = _outside_atoms(nodes, evaluations, label)
        changes = consensus.changes(_BASE, label)
        effects.append(
            ViolinStiffnessEffect(
                group,
                atom,
                factor,
                label,
                changes,
                tuple(sorted(outside)),
                _outside(changes, outside),
                tuple(_evidence(samples, label, changes.joined + changes.separated)),
            )
        )
    return ViolinStiffnessScan(
        consensus,
        tuple(evaluations),
        tuple(effects),
        attribution=record(
            "scan_violin_stiffness",
            (RESIDUE_STIFFNESS, "scale existing springs incident on a single residue"),
            gnm_type=provider,
        ),
    )
