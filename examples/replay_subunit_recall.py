"""Compare per-subunit recall floors on four families and earlier controls."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import replay_interface_site_recovery as panel

from allomt import evaluate_site_recovery, summarize_recovery_panel

_DATA = panel._DATA
_PROTOCOL_SHA = "337ba6723cb156d19c0bc797cdda5fbc0fb20d2c7fe3e73f312ff6d772dbe0f4"
_CANDIDATES_SHA = "a727bddd8251cbc9eede81175daefb7aa0f9e39e9552717498ac0f4f2f5cb224"


def _describe(result):
    eligible = result.qualifying_overlaps
    best = max((row.jaccard for row in eligible), default=None)
    winners = [row for row in eligible if row.jaccard == best]
    geometry = next(r for r in result.rankings if r.method == "geometry")
    return {
        "min_subunit_recall": result.min_subunit_recall,
        "qualifying_pockets": len({row.site_id for row in eligible}),
        "matched_sites": result.matched_sites,
        "winning_pairs": [(row.mapping, row.site_id) for row in winners],
        "weakest_winning_side": min(
            (row.weakest_subunit_recall for row in winners), default=None
        ),
        "outcome": geometry.outcome,
        "best_rank": geometry.best_rank,
    }


def _positive_overlaps(result, ranks):
    """Keep one-sided hits visible even when no pocket spans the interface."""
    for row in result.overlaps:
        if not row.overlap_groups:
            continue
        parts = result.required_subunits[row.mapping]
        yield {
            **asdict(row),
            "geometry_rank": ranks[row.site_id],
            "hits_by_subunit": {
                label: len(set(groups).intersection(row.overlap_groups))
                for label, groups in parts.items()
            },
        }


def _compare(case, data, source, residues, protocol):
    analysis = panel.bts._recorded_analysis(data)
    references, parts = panel._reference_mappings(data, case, residues, source)
    results = [
        evaluate_site_recovery(
            analysis,
            references,
            required_subunits=parts,
            min_subunit_recall=floor,
            **protocol["thresholds"],
        )
        for floor in protocol["min_subunit_recall"]
    ]
    baseline = results[0]
    report = {
        "source": source,
        "candidate_count": len(analysis.candidates),
        "eligible_mappings": baseline.eligible_mappings,
        "required_subunits": baseline.required_subunits,
        "coverage_by_subunit": baseline.coverage_by_subunit,
        "mapped_counts": {
            label: {
                chain: sum(g is not None for g in groups)
                for chain, groups in subunits.items()
            }
            for label, subunits in parts.items()
        },
        "positive_overlaps": list(
            _positive_overlaps(baseline, analysis.ranks["geometry"])
        ),
        "best_attainable_minimum": max(
            (row.weakest_subunit_recall for row in baseline.overlaps), default=None
        ),
        "rules": [_describe(result) for result in results],
    }
    return report, results


def _paired(cases, index):
    """Compare each family with itself, counting ties once per family."""
    changes, improved, lost, lost_top = [], [], [], []
    for name, case in cases.items():
        baseline, current = case["rules"][0], case["rules"][index]
        if baseline["matched_sites"] and not current["matched_sites"]:
            lost.append(name)
        elif current["matched_sites"]:
            if set(baseline["matched_sites"]) != set(current["matched_sites"]):
                changes.append(name)
            if current["weakest_winning_side"] > baseline["weakest_winning_side"]:
                improved.append(name)
        if baseline["outcome"] == "recovered" and current["outcome"] != "recovered":
            lost_top.append(name)
    return {
        "changed_winners": changes,
        "improved_weakest_side": improved,
        "lost_matches": lost,
        "lost_top_three": lost_top,
        "meets_follow_up_rule": bool(improved) and not lost and not lost_top,
    }


def run(*, structures=None):
    """Replay every floor on fixed candidates, optionally rebuilding the four pairs."""
    pinned = panel.bts._pinned
    protocol = pinned(_DATA / "subunit_recall_protocol.json", _PROTOCOL_SHA)
    snapshots = pinned(_DATA / "subunit_recall_candidates.json", _CANDIDATES_SHA)
    cases, results = {}, {}
    for case, data in panel._cases(protocol, snapshots, structures):
        name = case["id"]
        report, results[name] = _compare(
            case, data, case["bound"]["pdb"], case["reference_groups"], protocol
        )
        cases[name] = {"family": case["family"], **report}

    controls = {}
    earlier = pinned(_DATA / "interface_site_protocol.json", panel._PROTOCOL_SHA)
    dimers = pinned(_DATA / "interface_site_candidates.json", panel._CANDIDATES_SHA)
    for case, data in panel._cases(earlier, dimers):
        controls[case["id"]], _ = _compare(
            case, data, case["bound"]["pdb"], case["reference_groups"], protocol
        )
    for case, data, source, residues in panel._bts_controls():
        controls[source], _ = _compare(case, data, source, residues, protocol)

    return {
        "protocol_sha256": _PROTOCOL_SHA,
        "candidates_sha256": _CANDIDATES_SHA,
        "thresholds": protocol["thresholds"],
        "cases": cases,
        "controls": controls,
        "new_cases_only": [
            {
                "min_subunit_recall": floor,
                "summary": asdict(
                    summarize_recovery_panel(
                        {name: rows[i] for name, rows in results.items()},
                        methods=("geometry",),
                        baseline="geometry",
                        top_k=protocol["thresholds"]["top_k"],
                    )
                ),
                "versus_one_hit": _paired(cases, i) if i else None,
            }
            for i, floor in enumerate(protocol["min_subunit_recall"])
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures", type=Path, help="Verify the four new assembly pairs"
    )
    args = parser.parse_args()
    result = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
