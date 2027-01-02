"""Complete-linkage clustering and condition sensitivity for received CHESCA panels."""

from dataclasses import dataclass
from heapq import heappop, heappush
from itertools import combinations

from ._ackredit import CitedResult, record
from ._references import CHESCA_COMPLETE_LINKAGE
from .functional_mutation import ResidueIdentity
from .nmr_allostery import CHESCACorrelations, _correlation
from .nmr_interpretation import _combined


def _residue_key(residue):
    return residue.chain_id, residue.residue_id, residue.residue_name


def _complete_linkage(residues, similarities, cutoff):
    """Keep only edges that can meet the cut after taking cluster minima."""
    groups = {i: (i,) for i in range(len(residues))}
    neighbors = {i: {} for i in groups}
    queue = []
    index = {residue: i for i, residue in enumerate(residues)}
    for first, second, similarity in similarities:
        if similarity is None or similarity < cutoff:
            continue
        i, j = sorted((index[first], index[second]))
        neighbors[i][j] = neighbors[j][i] = similarity
        heappush(queue, (-similarity, groups[i], groups[j], i, j))

    next_id = len(groups)
    while queue:
        _, _, _, i, j = heappop(queue)
        if i not in groups or j not in groups:
            continue
        merged = tuple(sorted((*groups.pop(i), *groups.pop(j))))
        left, right = neighbors.pop(i), neighbors.pop(j)
        groups[next_id] = merged
        neighbors[next_id] = {}
        for other in left.keys() & right.keys() & groups.keys():
            similarity = min(left[other], right[other])
            neighbors[other][next_id] = neighbors[next_id][other] = similarity
            a, b = sorted((next_id, other), key=groups.__getitem__)
            heappush(queue, (-similarity, groups[a], groups[b], a, b))
        for other in left.keys() | right.keys():
            if other in neighbors:
                neighbors[other].pop(i, None)
                neighbors[other].pop(j, None)
        next_id += 1
    return tuple(tuple(residues[i] for i in group) for group in sorted(groups.values()))


@dataclass(frozen=True)
class CHESCACompleteLinkage(CitedResult):
    analysis: CHESCACorrelations
    clusters: tuple[tuple[ResidueIdentity, ...], ...]


def cluster_chesca_complete_linkage(analysis):
    """Apply the complete-linkage stage to the received absolute correlations.

    Every within-cluster pair must reach the received cutoff. Ties are broken
    by ordered residue identity. This stage leaves functional cluster merging
    and activation assignment to separate analyses.
    """
    if not isinstance(analysis, CHESCACorrelations):
        raise TypeError("supply a CHESCACorrelations result")
    excluded = {r for r, _ in analysis.excluded}
    residues = tuple(
        sorted(
            (p.residue for p in analysis.profiles if p.residue not in excluded),
            key=_residue_key,
        )
    )
    clusters = _complete_linkage(
        residues,
        ((p.first, p.second, abs(p.correlation)) for p in analysis.pairs),
        analysis.absolute_correlation_cutoff,
    )
    criteria = (
        (
            (
                CHESCA_COMPLETE_LINKAGE,
                "complete linkage on the supplied CHESCA correlations",
            ),
        )
        if analysis.pairs
        else ()
    )
    return CHESCACompleteLinkage(
        analysis,
        clusters,
        attribution=record("cluster_chesca_complete_linkage", *criteria),
    )


@dataclass(frozen=True)
class CHESCAConditionDeletion:
    omitted_condition: str
    clusters: tuple[tuple[ResidueIdentity, ...], ...]
    unresolved: tuple[ResidueIdentity, ...]


@dataclass(frozen=True)
class CHESCAClusterPairSupport:
    first: ResidueIdentity
    second: ResidueIdentity
    co_clustered: int
    evaluable: int


@dataclass(frozen=True)
class CHESCAClusterSensitivity(CitedResult):
    reference: CHESCACompleteLinkage
    deletions: tuple[CHESCAConditionDeletion, ...]
    pairs: tuple[CHESCAClusterPairSupport, ...]
    status: str


def assess_chesca_cluster_sensitivity(reference):
    """Recluster after each condition deletion on the original eligible residue axis.

    Excluded full-panel residues cannot enter. Unresolved shortened profiles
    reduce pair coverage. Co-clustering counts describe condition sensitivity,
    with no independent-replicate or statistical interval interpretation.
    """
    if not isinstance(reference, CHESCACompleteLinkage):
        raise TypeError("supply a CHESCACompleteLinkage result")
    analysis = reference.analysis
    if len(analysis.conditions) < 4:
        raise ValueError("condition deletion needs at least four original conditions")
    residues = tuple(
        sorted((r for group in reference.clusters for r in group), key=_residue_key)
    )
    residue_set = set(residues)
    values = {
        p.residue: _combined(p, analysis.nitrogen_scale)
        for p in analysis.profiles
        if p.residue in residue_set
    }
    tracked = tuple(
        pair for group in reference.clusters for pair in combinations(group, 2)
    )
    support = {pair: [0, 0] for pair in tracked}
    deletions = []
    criterion_executed = False
    for i, condition in enumerate(analysis.conditions):
        shortened = {r: row[:i] + row[i + 1 :] for r, row in values.items()}
        eligible = tuple(
            r
            for r in residues
            if max(shortened[r]) - min(shortened[r]) > analysis.minimum_combined_range
            and _correlation(shortened[r], shortened[r]) is not None
        )
        eligible_set = set(eligible)
        similarities = (
            (
                p.first,
                p.second,
                None if p.leave_one_out[i][1] is None else abs(p.leave_one_out[i][1]),
            )
            for p in analysis.pairs
            if p.first in eligible_set and p.second in eligible_set
        )
        groups = _complete_linkage(
            eligible, similarities, analysis.absolute_correlation_cutoff
        )
        criterion_executed |= len(eligible) >= 2
        membership = {r: index for index, group in enumerate(groups) for r in group}
        for (a, b), counts in support.items():
            if a in membership and b in membership:
                counts[0] += membership[a] == membership[b]
                counts[1] += 1
        deletions.append(
            CHESCAConditionDeletion(
                condition, groups, tuple(r for r in residues if r not in eligible_set)
            )
        )
    criteria = (
        ((CHESCA_COMPLETE_LINKAGE, "complete-linkage cuts after condition deletion"),)
        if criterion_executed
        else ()
    )
    return CHESCAClusterSensitivity(
        reference,
        tuple(deletions),
        tuple(CHESCAClusterPairSupport(a, b, *support[a, b]) for a, b in tracked),
        "no_reference_cluster_pairs"
        if not tracked
        else "compared"
        if any(counts[1] for counts in support.values())
        else "no_evaluable_cluster_pairs",
        attribution=record("assess_chesca_cluster_sensitivity", *criteria),
    )
