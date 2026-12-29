"""Measure stability of aligned violin communities in a crossed panel."""

from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from itertools import combinations
from math import comb

from ._ackredit import CitedResult, record
from ._references import CONSENSUS_INDEX, NETWORK_CONSENSUS
from .functional_modulation import _text
from .site_assessment import ReceptorContext
from .violin import ViolinComparison, _membership, _representatives

_Pair = tuple[int, int]


@dataclass(frozen=True)
class ViolinRun:
    """One comparison at a named setting for one replicate and edge order.

    The comparison supplies its own tie_break. Each setting names a
    parameter combination, including the correlation threshold.
    """

    replicate: str
    setting: str
    comparison: ViolinComparison


@dataclass(frozen=True)
class PairDisagreement:
    """Run pairs differing on one axis, with all other axes held fixed."""

    different: int
    comparable: int
    possible: int

    @property
    def fraction(self) -> float | None:
        return self.different / self.comparable if self.comparable else None


@dataclass(frozen=True)
class CommunityPairConsensus:
    """Coassignment in run order, with None for a disconnected atom pair."""

    atoms: _Pair
    together: tuple[bool | None, ...]
    supported: int
    fraction: float | None
    by_replicate: PairDisagreement
    by_setting: PairDisagreement
    by_tie_break: PairDisagreement
    representative_group: int | None

    @property
    def bridge_fraction(self) -> float | None:
        """Fraction split among reachable maps for a declared residue pair."""
        if self.representative_group is None or not self.supported:
            return None
        return self.together.count(False) / self.supported


@dataclass(frozen=True)
class CommunityConsensus:
    """One condition and graph, with unanimous cores including singletons."""

    label: str
    contact_only: bool
    cores: tuple[tuple[int, ...], ...]
    pairs: tuple[CommunityPairConsensus, ...]


@dataclass(frozen=True)
class ConsensusChange:
    """Disjoint classes of atom pairs, plus unanimous residue bridge changes."""

    joined: tuple[_Pair, ...]
    separated: tuple[_Pair, ...]
    unchanged: tuple[_Pair, ...]
    intermittent: tuple[_Pair, ...]
    opposed: tuple[_Pair, ...]
    incomplete: tuple[_Pair, ...]
    gained_bridges: tuple[int, ...]
    lost_bridges: tuple[int, ...]


@dataclass(frozen=True)
class ViolinReplication:
    """Directed coassignment changes across two disjoint sets of replicates.

    A candidate joins or separates unanimously in discovery. Evaluating
    the same pair requires agreement across all validation cells too.
    Keep the original classifications so missing support and disagreements
    remain distinguishable, including changes unique to validation.
    """

    before: str
    after: str
    contact_only: bool
    discovery_replicates: tuple[str, ...]
    validation_replicates: tuple[str, ...]
    discovery: ConsensusChange
    validation: ConsensusChange

    @property
    def candidates(self) -> tuple[_Pair, ...]:
        return tuple(sorted(self.discovery.joined + self.discovery.separated))

    @property
    def repeated(self) -> tuple[_Pair, ...]:
        a, b = self.discovery, self.validation
        return tuple(
            sorted(
                (set(a.joined) & set(b.joined)) | (set(a.separated) & set(b.separated))
            )
        )

    @property
    def reversed(self) -> tuple[_Pair, ...]:
        a, b = self.discovery, self.validation
        return tuple(
            sorted(
                (set(a.joined) & set(b.separated)) | (set(a.separated) & set(b.joined))
            )
        )

    @property
    def fraction(self) -> float | None:
        """Fraction repeated among all discovery candidates, including unsupported ones."""
        n = len(self.discovery.joined) + len(self.discovery.separated)
        return len(self.repeated) / n if n else None


@dataclass(frozen=True)
class ViolinConsensus(CitedResult):
    """Pair evidence across a balanced panel, preserving the input analyses."""

    reference: ReceptorContext
    runs: tuple[ViolinRun, ...]
    maps: tuple[CommunityConsensus, ...]

    def map_for(self, label: str, *, contact_only: bool = False) -> CommunityConsensus:
        """Return the weighted or unit-contact consensus for one condition."""
        if not isinstance(contact_only, bool):
            raise TypeError("contact_only must be boolean")
        for item in self.maps:
            if item.label == label and item.contact_only == contact_only:
                return item
        raise KeyError(label)

    def changes(
        self, before: str, after: str, *, contact_only: bool = False
    ) -> ConsensusChange:
        """Classify within-run changes, preserving missing support and reversals.

        Joined and separated require agreement in every paired comparison.
        An incomplete pair lacks reachability on either side in at least one
        run. Among complete pairs, opposite changes take precedence over
        intermittent changes (a single direction mixed with no change).
        """
        source = self.map_for(before, contact_only=contact_only)
        target = self.map_for(after, contact_only=contact_only)
        indices = tuple((i, i) for i in range(len(self.runs)))
        return _changes(source, target, indices)

    def against_contacts(self, label: str) -> ConsensusChange:
        """Compare the unit-contact baseline to the weighted map within each run."""
        indices = tuple((i, i) for i in range(len(self.runs)))
        return _changes(
            self.map_for(label, contact_only=True), self.map_for(label), indices
        )

    def replication(
        self,
        before: str,
        after: str,
        *,
        discovery: Iterable[str],
        validation: Iterable[str],
        contact_only: bool = False,
    ) -> ViolinReplication:
        """Reassess unanimous changes on withheld replicates of the same panel.

        Partition all replicate labels between two nonempty sets. Every
        setting and tie order for a replicate stays on its side. The caller
        must prevent sample overlap and leakage in upstream model selection.
        This comparison reads stored assignments without refitting graphs.
        """
        if before == after:
            raise ValueError("use distinct conditions")
        source = self.map_for(before, contact_only=contact_only)
        target = self.map_for(after, contact_only=contact_only)
        groups = []
        for labels in (discovery, validation):
            if isinstance(labels, (str, bytes)):
                raise TypeError("supply an iterable of replicate labels")
            names = tuple(labels)
            for name in names:
                _text(name, "replicate")
            if not names or len(set(names)) != len(names):
                raise ValueError("each subset needs distinct replicate labels")
            groups.append(set(names))
        left, right = groups
        if left & right or left | right != {r.replicate for r in self.runs}:
            raise ValueError("partition all replicates without overlap")

        def changes_for(group):
            indices = tuple(
                (i, i) for i, run in enumerate(self.runs) if run.replicate in group
            )
            return _changes(source, target, indices)

        return ViolinReplication(
            before,
            after,
            contact_only,
            tuple(sorted(left)),
            tuple(sorted(right)),
            changes_for(left),
            changes_for(right),
        )

    def setting_changes(
        self, label: str, before: str, after: str, *, contact_only: bool = False
    ) -> ConsensusChange:
        """Contrast settings within one condition, matching replicates and tie orders."""
        view = self.map_for(label, contact_only=contact_only)
        # Cells are complete and ordered by replicate, setting, tie order.
        by_setting = {}
        for i, run in enumerate(self.runs):
            by_setting.setdefault(run.setting, []).append(i)
        indices = tuple(zip(by_setting[before], by_setting[after], strict=True))
        return _changes(view, view, indices)


def _changes(source, target, indices):
    joined, separated, same = [], [], []
    intermittent, opposed, incomplete = [], [], []
    gained, lost = [], []
    for a, b in zip(source.pairs, target.pairs, strict=True):
        transitions = {(a.together[i], b.together[j]) for i, j in indices}
        if any(x is None or y is None for x, y in transitions):
            incomplete.append(a.atoms)
            continue
        changes = {y - x for x, y in transitions}
        if changes == {1}:
            joined.append(a.atoms)
            if a.representative_group is not None:
                lost.append(a.representative_group)
        elif changes == {-1}:
            separated.append(a.atoms)
            if a.representative_group is not None:
                gained.append(a.representative_group)
        elif changes == {0}:
            same.append(a.atoms)
        elif {-1, 1} <= changes:
            opposed.append(a.atoms)
        else:
            intermittent.append(a.atoms)
    return ConsensusChange(
        tuple(joined),
        tuple(separated),
        tuple(same),
        tuple(intermittent),
        tuple(opposed),
        tuple(incomplete),
        tuple(sorted(gained)),
        tuple(sorted(lost)),
    )


def _panel(runs):
    cells, thresholds, inputs = {}, {}, {}
    used = set()
    axes = [set(), set(), set()]
    for run in runs:
        if not isinstance(run, ViolinRun) or not isinstance(
            run.comparison, ViolinComparison
        ):
            raise TypeError("each run must be a ViolinRun with a ViolinComparison")
        _text(run.replicate, "replicate")
        _text(run.setting, "setting")
        result = run.comparison
        key = (run.replicate, run.setting, result.tie_break)
        if key in cells:
            raise ValueError("duplicate replicate, setting and tie order")
        if id(result) in used:
            raise ValueError("the same comparison cannot occupy two panel cells")
        used.add(id(result))
        if (
            thresholds.setdefault(run.setting, result.min_abs_correlation)
            != result.min_abs_correlation
        ):
            raise ValueError("use one correlation threshold per setting")
        evidence = {
            row.label: (row.receptor, row.atom_map, row.provenance, row.contacts)
            for row in result.configurations
        }
        if not evidence or len(evidence) != len(result.configurations):
            raise ValueError("each comparison needs unique configuration labels")
        if inputs.setdefault(key[:2], evidence) != evidence:
            raise ValueError("tie orders must use identical mapped inputs")
        cells[key] = run
        for axis, value in zip(axes, key, strict=True):
            axis.add(value)
    if len(cells) < 2:
        raise ValueError("supply at least two runs")
    replicates, settings, orders = axes
    if len(cells) != len(replicates) * len(settings) * len(orders):
        raise ValueError("supply a complete replicate by setting by tie order panel")
    ordered = sorted(cells)
    return tuple(cells[k] for k in ordered), tuple(
        _strata(ordered, axis) for axis in range(3)
    )


def _strata(keys, axis):
    """Group run indices by the other two factors once for the whole panel."""
    groups = defaultdict(list)
    for i, key in enumerate(keys):
        groups[key[:axis] + key[axis + 1 :]].append(i)
    return tuple(tuple(g) for g in groups.values() if len(g) > 1)


def _disagreement(values, strata):
    different = comparable = possible = 0
    for indices in strata:
        same = apart = 0
        for i in indices:
            if values[i] is True:
                same += 1
            elif values[i] is False:
                apart += 1
        different += same * apart
        comparable += comb(same + apart, 2)
        possible += comb(len(indices), 2)
    return PairDisagreement(different, comparable, possible)


def _coordinates(runs):
    first = runs[0].comparison
    nodes = tuple(sorted(a for a, _ in first.configurations[0].atom_map))
    roles = set(first.backbone_sidechains)
    _, groups = _representatives(nodes, first.reference, first.backbone_sidechains)
    representatives = {tuple(sorted(pair)): group for group, pair in groups.items()}
    rows = {c.label: [] for c in first.configurations}
    for run in runs:
        result = run.comparison
        if (
            result.reference != first.reference
            or set(result.backbone_sidechains) != roles
        ):
            raise ValueError("all runs must share a reference and representative roles")
        if {c.label for c in result.configurations} != rows.keys():
            raise ValueError("all runs must cover the same configuration labels")
        for row in result.configurations:
            if tuple(sorted(a for a, _ in row.atom_map)) != nodes:
                raise ValueError("all runs must cover the same reference atoms")
            rows[row.label].append(row)
    return nodes, representatives, rows


def _assignments(graph, nodes):
    # Local community numbers can change freely from one run to the next.
    components = _membership(graph.levels[0])
    selected = _membership(graph.selected)
    for level in (graph.levels[0], graph.selected):
        if tuple(sorted(a for group in level.communities for a in group)) != nodes:
            raise ValueError(
                "each partition must cover the reference atoms exactly once"
            )
    if any(
        len({components[a] for a in group}) != 1 for group in graph.selected.communities
    ):
        raise ValueError("a community cannot span disconnected components")
    return components, selected


def _consensus(label, rows, contact_only, nodes, representatives, strata):
    assignments = tuple(
        _assignments(row.contact_only if contact_only else row.weighted, nodes)
        for row in rows
    )
    cores = defaultdict(list)
    for atom in nodes:
        signature = tuple(selected[atom] for _, selected in assignments)
        cores[signature].append(atom)

    pairs = []
    for a, b in combinations(nodes, 2):
        together = tuple(
            selected[a] == selected[b] if components[a] == components[b] else None
            for components, selected in assignments
        )
        supported = len(together) - together.count(None)
        pairs.append(
            CommunityPairConsensus(
                (a, b),
                together,
                supported,
                together.count(True) / supported if supported else None,
                *(_disagreement(together, axis) for axis in strata),
                representatives.get((a, b)),
            )
        )
    return CommunityConsensus(
        label, contact_only, tuple(tuple(c) for c in cores.values()), tuple(pairs)
    )


def assess_violin_consensus(runs: Iterable[ViolinRun]) -> ViolinConsensus:
    """Assess aligned community maps across replicates, settings and tie orders.

    Supply at least two results of compare_violin_communities in a complete
    crossed design. Label each input with its replicate and parameter setting.
    Independence is a property of the supplied replicates. Repeating an edge
    order or changing a cutoff on the same sample adds no replicates.

    Each atom pair contributes one binary coassignment per reachable map.
    Results retain that vector in sorted (replicate, setting, tie_break) order,
    its conditional fraction and disagreement on each axis with all other
    axes fixed. Unanimous cores intersect the original selected partitions.
    Weighted and contact-only graphs are assessed separately.

    Use result.map_for(label) to inspect a condition and result.changes(a, b)
    for paired contrasts. Use result.setting_changes(label, a, b) to compare
    settings and result.against_contacts(label) to isolate the graph choice.
    A setting names the same parameters across replicates. Distinct settings
    may use distinct correlation thresholds. Supply a separate comparison
    for each cell.
    """
    panel, strata = _panel(runs)
    nodes, representatives, rows = _coordinates(panel)
    maps = tuple(
        _consensus(label, rows[label], control, nodes, representatives, strata)
        for label in sorted(rows)
        for control in (False, True)
    )
    criteria = []
    if len(nodes) > 1:
        criteria = [
            (
                CONSENSUS_INDEX,
                "pairwise consensus index with graph reachability as eligibility",
            ),
            (NETWORK_CONSENSUS, "coassignment matrix across community partitions"),
        ]
    return ViolinConsensus(
        panel[0].comparison.reference,
        panel,
        maps,
        attribution=record("assess_violin_consensus", *criteria),
    )
