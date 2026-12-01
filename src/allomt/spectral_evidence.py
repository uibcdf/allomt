"""Map provider mode-shift evidence onto allosteric candidate selections."""

from collections.abc import Iterable, Mapping
from copy import deepcopy
from dataclasses import dataclass
from itertools import chain
from math import isfinite

from .site_assessment import (
    ReceptorContext,
    SiteScore,
    _atoms,
    _check_node_map,
    _groups,
    _index,
)
from .site_prioritization import _score_ranks


@dataclass(frozen=True)
class SpectralSiteScore:
    """One site measurement and the missing original groups in that scan."""

    score: SiteScore
    missing_groups: tuple[int, ...]


@dataclass(frozen=True)
class SpectralSiteEvidence:
    """Mapped ESSA and APOP mechanical evidence on a fixed candidate axis."""

    receptor: ReceptorContext
    sites: dict[str, tuple[int, ...]]
    measurements: dict[str, dict[str, SpectralSiteScore]]
    ranks: dict[str, dict[str, int | None]]
    scans: dict[str, dict]


def _scan_axis(scan, receptor, operation):
    if scan.attribution.get("operation") != operation:
        raise ValueError(f"expected an ElastNetMT {operation.upper()} scan")
    if scan.metadata.get("source_frame") != receptor.structure_index:
        raise ValueError("scan source_frame must match the receptor structure_index")
    size = len(receptor.atom_groups)
    axes = tuple(
        _atoms(atoms, "scan target atoms", size) for atoms in scan.target_atoms
    )
    if len(axes) != len(scan.targets) or len(axes) != len(scan.mean_shift_percent):
        raise ValueError("scan targets, atom selections and shifts must share an axis")
    _check_node_map(scan.metadata, receptor, chain.from_iterable(axes), operation)
    return axes


def _site_score(method, raw, expected, observed):
    missing = tuple(sorted(expected - observed))
    value = float(raw) if raw is not None else None
    if value is not None and not isfinite(value):
        raise ValueError("scan mode shifts must be finite or absent")
    return SpectralSiteScore(
        SiteScore(
            "mean mode shift",
            None if missing else value,
            "percent",
            method,
            "ElastNetMT ModeShiftScan",
        ),
        missing,
    )


def _essa_measurements(scan, receptor, groups):
    axes = _scan_axis(scan, receptor, "essa")
    targets = tuple(_index(group, "ESSA target group") for group in scan.targets)
    if len(set(targets)) != len(targets) or any(
        _groups(atoms, receptor.atom_groups) != {group} or len(atoms) != 1
        for group, atoms in zip(targets, axes, strict=True)
    ):
        raise ValueError("ESSA targets must identify their unique modeled residue")
    if not groups:
        return {}
    summaries = scan.aggregate_essa(
        {label: tuple(sorted(members)) for label, members in groups.items()}
    )
    return {
        label: _site_score(
            "ESSA",
            summaries[label]["mean_shift_percent"],
            members,
            set(summaries[label]["scored_group_indices"]),
        )
        for label, members in groups.items()
    }


def _apop_measurements(scan, receptor, groups):
    axes = _scan_axis(scan, receptor, "apop")
    labels = tuple(scan.targets)
    if any(
        not isinstance(label, str) or label not in groups for label in labels
    ) or len(set(labels)) != len(labels):
        raise ValueError("APOP targets must uniquely identify declared sites")
    rows = {}
    for label, atoms, shift in zip(labels, axes, scan.mean_shift_percent, strict=True):
        observed = _groups(atoms, receptor.atom_groups)
        if observed - groups[label] or None in {
            receptor.atom_groups[atom] for atom in atoms
        }:
            raise ValueError(
                "APOP target atoms must project into their declared site groups"
            )
        rows[label] = _site_score("APOP mechanical", shift, groups[label], observed)
    return {
        label: rows[label]
        if label in rows
        else _site_score("APOP mechanical", None, members, set())
        for label, members in groups.items()
    }


def assess_spectral_site_evidence(
    receptor: ReceptorContext,
    sites: Mapping[str, Iterable[int]],
    *,
    essa=None,
    apop=None,
) -> SpectralSiteEvidence:
    """Rank candidates using the mechanical shifts from public ElastNetMT scans.

    Supply live or reopened ModeShiftScan results on this prepared receptor.
    ESSA uses the provider aggregation with equal weight per original residue
    group. APOP uses the mean mode shift for each labeled pocket perturbation.
    The APOP hydrophobic descriptor does not enter this mechanical ranking.
    Preserve provider parameters, node maps and attribution alongside the
    percent shifts. A candidate needs full group coverage for a rank.
    """
    candidates = {}
    groups = {}
    for label, atoms in sites.items():
        if not isinstance(label, str) or not label.strip():
            raise ValueError("site labels must be nonempty strings")
        selected = _atoms(atoms, f"site {label!r}", len(receptor.atom_groups))
        if any(receptor.atom_groups[atom] is None for atom in selected):
            raise ValueError("spectral site selections require mapped atom groups")
        candidates[label] = selected
        groups[label] = _groups(selected, receptor.atom_groups)
    measurements, scans = {}, {}
    for label, scan, measure in (
        ("essa_mean_shift", essa, _essa_measurements),
        ("apop_mechanical_shift", apop, _apop_measurements),
    ):
        if scan is not None:
            measurements[label] = measure(scan, receptor, groups)
            scans[label] = deepcopy(
                {
                    "parameters": scan.parameters,
                    "metadata": scan.metadata,
                    "attribution": scan.attribution,
                }
            )
    return SpectralSiteEvidence(
        receptor,
        candidates,
        measurements,
        {
            method: _score_ranks(
                {site: row.score.value for site, row in values.items()}
            )
            for method, values in measurements.items()
        },
        scans,
    )
