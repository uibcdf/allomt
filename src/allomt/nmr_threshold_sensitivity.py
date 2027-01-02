"""Compare already measured nuclear correlations across declared cluster cuts."""

from dataclasses import dataclass
from itertools import combinations

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import CHESCA_COMPLETE_LINKAGE
from .functional_modulation import _finite
from .functional_mutation import ResidueIdentity
from .nmr_cluster_stability import _complete_linkage, _residue_key
from .nmr_nuclear_concordance import CHESCANuclearConcordance, CHESCANuclearCut

_ResiduePair = tuple[ResidueIdentity, ResidueIdentity]


@dataclass(frozen=True)
class CHESCANuclearThresholdCut:
    cutoff: float
    cuts: tuple[CHESCANuclearCut, ...]
    jointly_evaluable_pairs: int
    nuclear_pairs: tuple[_ResiduePair, ...]
    combined_only_pairs: tuple[_ResiduePair, ...]
    nuclear_only_pairs: tuple[_ResiduePair, ...]


@dataclass(frozen=True)
class CHESCANuclearThresholdSensitivity(CitedResult):
    reference: CHESCANuclearConcordance
    scenarios: tuple[CHESCANuclearThresholdCut, ...]
    persistent_nuclear_pairs: tuple[_ResiduePair, ...]


def _co_clustered(groups):
    return {pair for group in groups for pair in combinations(group, 2)}


def assess_chesca_nuclear_thresholds(reference, *, cutoffs):
    """Re-cut the three existing matrices on their fixed eligible residue axes.

    Reuse the signed correlations from a nuclear comparison. Report pairs
    that co-cluster in both nuclei at all requested thresholds. Comparison
    with the combined cut uses only pairs evaluable in all three channels.
    Sensitivity to a cutoff grid is descriptive and uses one experimental panel.
    """
    if not isinstance(reference, CHESCANuclearConcordance):
        raise TypeError("supply a CHESCANuclearConcordance result")
    cutoffs = tuple(
        _finite(c, "cluster cutoff") for c in _sequence(cutoffs, "cluster cutoffs")
    )
    if (
        not cutoffs
        or len(set(cutoffs)) != len(cutoffs)
        or any(not 0 < c <= 1 for c in cutoffs)
    ):
        raise ValueError("supply distinct cluster cutoffs in (0, 1]")
    axes = {
        cut.channel: tuple(
            sorted((r for group in cut.clusters for r in group), key=_residue_key)
        )
        for cut in reference.cuts
    }
    scores = {channel: [] for channel in axes}
    jointly_evaluable = set()
    for pair in reference.pairs:
        identity = (pair.first, pair.second)
        correlations = (
            pair.proton_correlation,
            pair.nitrogen_correlation,
            pair.combined_correlation,
        )
        if None not in correlations:
            jointly_evaluable.add(identity)
        for channel, r in zip(
            ("proton", "nitrogen", "combined"), correlations, strict=True
        ):
            if r is not None:
                scores[channel].append((*identity, abs(r)))

    def ordered(pairs):
        return tuple(sorted(pairs, key=lambda p: tuple(_residue_key(r) for r in p)))

    scenarios = []
    persistent = None
    for cutoff in cutoffs:
        cuts = tuple(
            CHESCANuclearCut(
                cut.channel,
                _complete_linkage(axes[cut.channel], scores[cut.channel], cutoff),
                cut.unresolved,
            )
            for cut in reference.cuts
        )
        h, n, combined = (_co_clustered(cut.clusters) for cut in cuts)
        shared = h & n
        persistent = shared if persistent is None else persistent & shared
        scenarios.append(
            CHESCANuclearThresholdCut(
                cutoff,
                cuts,
                len(jointly_evaluable),
                ordered(shared),
                ordered((combined - shared) & jointly_evaluable),
                ordered((shared - combined) & jointly_evaluable),
            )
        )
    criteria = (
        (
            (
                CHESCA_COMPLETE_LINKAGE,
                "complete-linkage sensitivity across cutoffs on fixed H, N and combined axes",
            ),
        )
        if any(scores.values())
        else ()
    )
    return CHESCANuclearThresholdSensitivity(
        reference,
        tuple(scenarios),
        ordered(persistent),
        attribution=record("assess_chesca_nuclear_thresholds", *criteria),
    )
