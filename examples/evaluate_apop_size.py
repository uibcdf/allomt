"""Evaluate APOP size adjustments using previously recorded structural matches."""

import argparse
import json
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path

from _recorded_footprints import recorded_footprints

from allomt import (
    ReceptorContext,
    ReferenceMapping,
    SiteScore,
    SpectralSiteEvidence,
    SpectralSiteScore,
    evaluate_site_recovery,
    prioritize_apop_size_adjusted,
    summarize_recovery_panel,
)

_APOP = "apop_mechanical_shift"
_METHODS = (_APOP, "apop_shift_per_pair", "apop_size_matched_excess")


def _adjustments(row, analysis, protocol):
    saved = row["spectral_evidence"]
    receptor = ReceptorContext(**saved["receptor"])
    sites = {label: tuple(atoms) for label, atoms in saved["sites"].items()}
    if receptor != analysis.receptor or sites != {
        site.site_id: site.atoms for site in analysis.candidates
    }:
        raise ValueError(
            "APOP and baseline reports must describe the same footprint selections"
        )
    if _APOP not in saved["measurements"]:
        return None
    measurements = {
        label: SpectralSiteScore(
            SiteScore(**record["score"]), tuple(record["missing_groups"])
        )
        for label, record in saved["measurements"][_APOP].items()
    }
    return prioritize_apop_size_adjusted(
        SpectralSiteEvidence(
            receptor,
            sites,
            {_APOP: measurements},
            saved["ranks"],
            saved["scans"],
        ),
        max_size_ratio=protocol["max_size_ratio"],
        minimum_controls=protocol["minimum_controls"],
    )


def _evaluate_row(row, baseline, criteria, protocol):
    analysis = recorded_footprints(baseline)
    if row["status"] != "evaluated":
        raise ValueError(f"the spectral evaluation failed for {row['case']}")
    adjustment = _adjustments(row, analysis, protocol)
    unranked = {site.site_id: None for site in analysis.candidates}
    original_ranks = row["spectral_evidence"]["ranks"].get(_APOP, unranked)
    analysis = replace(analysis, ranks={_APOP: original_ranks})
    prior = baseline["distal_footprints"]["recovery"]
    recovery = evaluate_site_recovery(
        analysis,
        [ReferenceMapping(**reference) for reference in prior["references"]],
        top_k=criteria["top_k"],
        min_reference_coverage=criteria["min_reference_coverage"],
        min_jaccard=criteria["min_jaccard"],
        additional_rankings=adjustment.ranks
        if adjustment is not None
        else {method: unranked for method in _METHODS[1:]},
    )
    if list(recovery.matched_sites) != prior["matched_sites"]:
        raise ValueError("size adjustment changed the structural reference matches")
    if asdict(recovery.rankings[0]) != next(
        rank for rank in row["recovery"]["rankings"] if rank["method"] == _APOP
    ):
        raise ValueError("the recorded raw APOP rank differs from its replay")
    return {
        "case": row["case"],
        "unavailable_scans": row["unavailable_scans"],
        "size_adjustments": asdict(adjustment) if adjustment is not None else None,
        "recovery": asdict(recovery),
    }, recovery


def main(baseline_path, spectral_path, protocol_path, output):
    if output.exists():
        raise FileExistsError(output)
    baseline_bytes = baseline_path.read_bytes()
    spectral_bytes = spectral_path.read_bytes()
    protocol_bytes = protocol_path.read_bytes()
    protocol = json.loads(protocol_bytes)
    baseline_hash = sha256(baseline_bytes).hexdigest()
    spectral = json.loads(spectral_bytes)
    if (
        protocol["schema"] != 1
        or baseline_hash not in protocol["baseline_report_sha256s"]
        or spectral["baseline_report_sha256"] != baseline_hash
        or spectral["protocol_sha256"] not in protocol["spectral_protocol_sha256s"]
        or "apop" not in spectral["protocol"]
    ):
        raise ValueError(
            "the adjustment protocol must identify the baseline and spectral inputs"
        )
    baseline = json.loads(baseline_bytes)
    recorded = {row["case"]["id"]: row for row in baseline["results"]}
    case_ids = [row["case"] for row in spectral["results"]]
    expected = recorded.keys() & set(spectral["protocol"]["case_ids"])
    if set(case_ids) != expected or len(case_ids) != len(expected):
        raise ValueError("the spectral results must cover each declared case once")
    results, recoveries = [], {}
    for row in spectral["results"]:
        label = row["case"]
        result, recovery = _evaluate_row(
            row, recorded[label], baseline["protocol"], protocol
        )
        results.append(result)
        recoveries[label] = recovery
    report = {
        "schema": 1,
        "baseline_report_sha256": baseline_hash,
        "spectral_report_sha256": sha256(spectral_bytes).hexdigest(),
        "protocol_sha256": sha256(protocol_bytes).hexdigest(),
        "protocol": protocol,
        "results": results,
        "summary": asdict(
            summarize_recovery_panel(
                recoveries,
                methods=_METHODS,
                baseline=_APOP,
                top_k=baseline["protocol"]["top_k"],
            )
        ),
    }
    with output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-report", type=Path, required=True)
    parser.add_argument("--spectral-report", type=Path, required=True)
    parser.add_argument("--protocol", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    main(args.baseline_report, args.spectral_report, args.protocol, args.output)
