"""Compare APOP mechanical shifts with internal pair counts and size controls."""

from dataclasses import dataclass
from math import isfinite
from statistics import median

from .site_assessment import _atoms, _check_node_map, _groups, _index
from .site_prioritization import _score_ranks
from .spectral_evidence import SpectralSiteEvidence

_APOP = "apop_mechanical_shift"


@dataclass(frozen=True)
class ApopSizeAdjustment:
    """The observed shift and size comparisons for one fixed candidate."""

    site_id: str
    group_count: int
    mean_shift_percent: float | None
    modeled_pair_count: int | None
    shift_per_pair: float | None
    control_sites: tuple[str, ...]
    control_median: float | None
    matched_excess: float | None
    control_status: str


@dataclass(frozen=True)
class ApopSizePriorities:
    """Separate rankings and size-control coverage for a candidate cohort."""

    sites: tuple[ApopSizeAdjustment, ...]
    ranks: dict[str, dict[str, int | None]]
    max_size_ratio: float
    minimum_controls: int
    shift_unit: str = "percent"
    shift_per_pair_unit: str = "percent per modeled node pair"


def _observed_apop(evidence, groups):
    scan = evidence.scans.get(_APOP)
    measurements = evidence.measurements.get(_APOP)
    if scan is None or measurements is None or measurements.keys() != groups.keys():
        raise ValueError("supply mapped APOP measurements for the entire site axis")
    if scan["attribution"].get("operation") != "apop":
        raise ValueError("expected APOP scan attribution")
    metadata = scan["metadata"]
    if metadata.get("source_frame") != evidence.receptor.structure_index:
        raise ValueError("APOP source_frame must match the receptor structure_index")
    nodes = _check_node_map(metadata, evidence.receptor, (), "APOP")
    modeled_groups = _groups(nodes, evidence.receptor.atom_groups)
    if len(modeled_groups) != len(nodes):
        raise ValueError("size adjustment requires exactly one modeled node per group")

    values = {}
    for label, row in measurements.items():
        score = row.score
        if (
            score.method != "APOP mechanical"
            or score.unit != "percent"
            or score.quantity != "mean mode shift"
        ):
            raise ValueError(
                "size adjustment requires mean mechanical shifts in percent"
            )
        if score.value is not None and (
            row.missing_groups or groups[label] - modeled_groups
        ):
            raise ValueError(
                "a numeric APOP shift requires full modeled group coverage"
            )
        values[label] = score.value
    return values


def prioritize_apop_size_adjusted(
    evidence: SpectralSiteEvidence,
    *,
    max_size_ratio: float = 1.5,
    minimum_controls: int = 3,
) -> ApopSizePriorities:
    """Rank the mean shift per internal pair and the excess over peer shifts.

    Use mechanical APOP measurements from one scan with one node per modeled
    group. The pair-count score divides each complete shift by the number of
    unordered internal node pairs. The matched score subtracts the median raw
    shift of disjoint candidates whose larger-to-smaller group count ratio
    is within the declared limit. Every scored contrast requires the declared
    number of control sites.

    Controls are candidate regions of unknown regulatory status. Both scores
    retain their original site IDs. A site with one modeled group or an
    unavailable shift has neither size-adjusted rank. Insufficient peers
    leave the matched score unavailable while preserving the per-pair score.
    """
    count = _index(minimum_controls, "minimum_controls")
    if not count or not isfinite(max_size_ratio) or max_size_ratio < 1.0:
        raise ValueError(
            "require positive control count and a finite size ratio of at least one"
        )
    receptor_groups = evidence.receptor.atom_groups
    groups = {}
    for site, selection in evidence.sites.items():
        atoms = _atoms(selection, "spectral site atoms", len(receptor_groups))
        if any(receptor_groups[atom] is None for atom in atoms):
            raise ValueError("spectral site selections require mapped atom groups")
        groups[site] = _groups(atoms, receptor_groups)
    shifts = _observed_apop(evidence, groups)
    sizes = {site: len(members) for site, members in groups.items()}
    eligible = {
        site: size
        for site, size in sizes.items()
        if size >= 2 and shifts[site] is not None
    }

    results = []
    for site, size in sizes.items():
        shift = shifts[site]
        pairs = size * (size - 1) // 2 if shift is not None else None
        per_pair, controls, middle, excess = None, (), None, None
        if shift is None:
            status = "unavailable_shift"
        elif not pairs:
            status = "fewer_than_two_groups"
        else:
            per_pair = shift / pairs
            controls = tuple(
                peer
                for peer, peer_size in eligible.items()
                if groups[site].isdisjoint(groups[peer])
                and max(size, peer_size) / min(size, peer_size) <= max_size_ratio
            )
            status = "insufficient_controls"
            if len(controls) >= count:
                middle = median(shifts[peer] for peer in controls)
                excess = shift - middle
                status = "ranked"
        results.append(
            ApopSizeAdjustment(
                site, size, shift, pairs, per_pair, controls, middle, excess, status
            )
        )
    return ApopSizePriorities(
        tuple(results),
        {
            "apop_shift_per_pair": _score_ranks(
                {row.site_id: row.shift_per_pair for row in results}
            ),
            "apop_size_matched_excess": _score_ranks(
                {row.site_id: row.matched_excess for row in results}
            ),
        },
        max_size_ratio,
        count,
    )
