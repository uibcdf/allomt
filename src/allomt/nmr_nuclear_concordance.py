"""Independent proton and nitrogen CHESCA cuts on a shared residue assignment."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations

from ._ackredit import CitedResult, record
from ._references import CHESCA_COMPLETE_LINKAGE
from .functional_modulation import _finite
from .functional_mutation import ResidueIdentity
from .nmr_allostery import NMRShiftContext, NMRShiftProfile, _correlation, _panel
from .nmr_cluster_stability import _complete_linkage, _residue_key
from .nmr_interpretation import _combined


@dataclass(frozen=True)
class CHESCANuclearCut:
    channel: str
    clusters: tuple[tuple[ResidueIdentity, ...], ...]
    unresolved: tuple[ResidueIdentity, ...]


@dataclass(frozen=True)
class CHESCANuclearPair:
    first: ResidueIdentity
    second: ResidueIdentity
    proton_correlation: float | None
    nitrogen_correlation: float | None
    combined_correlation: float | None
    proton_co_clustered: bool | None
    nitrogen_co_clustered: bool | None
    combined_co_clustered: bool | None


@dataclass(frozen=True)
class CHESCANuclearConcordance(CitedResult):
    context: NMRShiftContext
    conditions: tuple[str, ...]
    profiles: tuple[NMRShiftProfile, ...]
    nitrogen_scale: float
    cutoff: float
    unassigned: tuple[ResidueIdentity, ...]
    cuts: tuple[CHESCANuclearCut, ...]
    shared_clusters: tuple[tuple[ResidueIdentity, ...], ...]
    pairs: tuple[CHESCANuclearPair, ...]


def compare_chesca_nuclear_clusters(
    context, *, conditions, profiles, cutoff=0.95, nitrogen_scale=0.2
):
    """Compare separate H/N complete-linkage cuts with a combined-shift control.

    Intersect cluster memberships from the separate H and N cuts. This is the
    separate-nucleus clustering stage of CHESCA-I. Functional assignment
    requires additional independently supplied evidence. Unresolved channels
    are explicit, and the two measured nuclei are not independent replicates.
    """
    conditions, profiles, scale = _panel(context, conditions, profiles, nitrogen_scale)
    cutoff = _finite(cutoff, "cluster cutoff")
    if len(conditions) < 3 or not 0 < cutoff <= 1:
        raise ValueError("require at least three conditions and 0 < cutoff <= 1")
    rows = sorted(profiles, key=lambda p: _residue_key(p.residue))
    unassigned = tuple(p.residue for p in rows if None in p.shifts)
    complete = tuple(p for p in rows if None not in p.shifts)
    residues = tuple(p.residue for p in complete)
    axes = (
        ("proton", {p.residue: tuple(s.proton for s in p.shifts) for p in complete}),
        (
            "nitrogen",
            {p.residue: tuple(s.nitrogen for s in p.shifts) for p in complete},
        ),
        ("combined", {p.residue: _combined(p, scale) for p in complete}),
    )
    pairs = tuple(combinations(residues, 2))
    cuts, memberships, correlations = [], [], []
    for channel, shifts in axes:
        eligible = tuple(
            r for r in residues if _correlation(shifts[r], shifts[r]) is not None
        )
        eligible_set = set(eligible)
        r_values = {
            (a, b): _correlation(shifts[a], shifts[b])
            for a, b in combinations(eligible, 2)
        }
        clusters = _complete_linkage(
            eligible, ((a, b, abs(r)) for (a, b), r in r_values.items()), cutoff
        )
        cuts.append(
            CHESCANuclearCut(
                channel, clusters, tuple(r for r in residues if r not in eligible_set)
            )
        )
        memberships.append({r: i for i, group in enumerate(clusters) for r in group})
        correlations.append(r_values)

    proton, nitrogen, _ = memberships
    shared = defaultdict(list)
    for r in residues:
        if r in proton and r in nitrogen:
            shared[proton[r], nitrogen[r]].append(r)
    shared_clusters = tuple(tuple(group) for group in shared.values() if len(group) > 1)
    paired_results = tuple(
        CHESCANuclearPair(
            a,
            b,
            *(values.get((a, b)) for values in correlations),
            *(m[a] == m[b] if a in m and b in m else None for m in memberships),
        )
        for a, b in pairs
    )
    criteria = ()
    if correlations[0] and correlations[1]:
        criteria = (
            (
                CHESCA_COMPLETE_LINKAGE,
                "separate H/N complete linkage and concordant cluster memberships (CHESCA-I stage)",
            ),
        )
    elif any(correlations):
        criteria = (
            (
                CHESCA_COMPLETE_LINKAGE,
                "complete linkage on available chemical-shift channels",
            ),
        )
    return CHESCANuclearConcordance(
        context,
        conditions,
        profiles,
        scale,
        cutoff,
        unassigned,
        tuple(cuts),
        shared_clusters,
        paired_results,
        attribution=record("compare_chesca_nuclear_clusters", *criteria),
    )
