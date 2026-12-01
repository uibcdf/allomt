"""Evaluate ESSA and APOP evidence on previously recorded distal footprints."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from hashlib import sha256
from multiprocessing import get_context
from pathlib import Path

import elastnetmt as enm
from evaluate_design_panel import _atom_labels, _load_structure

from allomt import (
    DesignAnalysis,
    DesignCandidate,
    ReceptorContext,
    ReferenceMapping,
    assess_spectral_site_evidence,
    combine_site_ranks,
    evaluate_site_recovery,
    summarize_recovery_panel,
)

_BASELINE = "residue_matched_contrast"
_METHODS = {
    "essa_mean_shift": "residue_prs_and_essa",
    "apop_mechanical_shift": "residue_prs_and_apop",
}


def _footprints(row):
    prior = row["distal_footprints"]
    projection = prior["projection"]
    sites = {
        site["site_id"]: DesignCandidate(
            site["site_id"], tuple(site["atoms"]), tuple(site["groups"])
        )
        for parent in projection["pockets"]
        for site in parent["footprints"]
    }
    return DesignAnalysis(
        ReceptorContext(**projection["receptor"]),
        tuple(projection["functional_atoms"]),
        row["analysis"]["control_regions"],
        tuple(sites.values()),
        prior["scores"],
        {_BASELINE: prior["residue_matched_priorities"]["ranks"][_BASELINE]},
        None,
        None,
        None,
    )


def _run_scans(model, positions, protocol):
    scans, unavailable = {}, {}
    cohort = tuple(
        sorted({position for selected in positions.values() for position in selected})
    )
    operations = (
        ("essa", enm.scan_residues, cohort),
        ("apop", enm.scan_pockets, positions),
    )
    for name, operation, selection in operations:
        try:
            if selection:
                scans[name] = operation(model, selection, **protocol[name])
        except (enm.DegenerateNetworkError, enm.InvalidSpectrumError) as error:
            unavailable[name] = {
                "error_type": type(error).__name__,
                "error": str(error),
            }
    return scans, unavailable


def _run_case(row, structures, protocol, criteria):
    case = row["case"]
    analysis = _footprints(row)
    receptor = analysis.receptor
    apo = _load_structure(structures, case["apo"])
    fields, keys = _atom_labels(apo)
    checked_receptor = ReceptorContext(
        case["apo"]["sha256"], "+".join(case["chains"]), tuple(fields["group_index"])
    )
    if receptor != checked_receptor:
        raise ValueError("the recorded footprints use a different receptor")
    ca_atoms = tuple(
        atom
        for atom, key in enumerate(keys)
        if key[0] in case["chains"]
        and fields["group_type"][atom] == "amino acid"
        and fields["atom_name"][atom] == "CA"
    )
    chain_query = " or ".join(
        f"chain_id == {json.dumps(chain)}" for chain in case["chains"]
    )
    selection = f'atom_name == "CA" and group_type == "amino acid" and ({chain_query})'
    model = enm.GaussianNetworkModel(
        apo, selection=selection, cutoff=protocol["cutoff"], pbc=False
    )
    if tuple(model.atom_indices) != ca_atoms:
        raise ValueError("the GNM changed the prepared node order")
    group_positions = {
        receptor.atom_groups[atom]: index for index, atom in enumerate(ca_atoms)
    }
    if len(group_positions) != len(ca_atoms):
        raise ValueError("the GNM requires one node per residue")
    selections = {
        site.site_id: tuple(
            sorted(
                group_positions[group]
                for group in site.groups
                if group in group_positions
            )
        )
        for site in analysis.candidates
    }
    scans, unavailable = _run_scans(
        model,
        {label: selection for label, selection in selections.items() if selection},
        protocol,
    )
    evidence = assess_spectral_site_evidence(
        receptor, {site.site_id: site.atoms for site in analysis.candidates}, **scans
    )
    unranked = dict.fromkeys(selections)
    spectral_ranks = {
        method: evidence.ranks.get(method, unranked) for method in _METHODS
    }
    consensus = {
        name: combine_site_ranks(
            {_BASELINE: analysis.ranks[_BASELINE], method: spectral_ranks[method]}
        )
        for method, name in _METHODS.items()
    }
    extra = spectral_ranks | {name: result.ranks for name, result in consensus.items()}
    prior = row["distal_footprints"]["recovery"]
    recovery = evaluate_site_recovery(
        analysis,
        [ReferenceMapping(**reference) for reference in prior["references"]],
        top_k=criteria["top_k"],
        min_reference_coverage=criteria["min_reference_coverage"],
        min_jaccard=criteria["min_jaccard"],
        additional_rankings=extra,
    )
    if list(recovery.matched_sites) != prior["matched_sites"]:
        raise ValueError("the spectral evaluation changed the reference matches")
    return {
        "case": case["id"],
        "status": "evaluated",
        "unavailable_scans": unavailable,
        "spectral_evidence": asdict(evidence),
        "consensus": {name: asdict(result) for name, result in consensus.items()},
        "recovery": asdict(recovery),
    }, recovery


def _evaluate_case(arguments):
    row, structures, protocol, criteria = arguments
    label = row["case"]["id"]
    try:
        result, recovery = _run_case(row, structures, protocol, criteria)
        json.dumps(result, allow_nan=False)
    except Exception as error:
        recovery = None
        result = {
            "case": label,
            "status": "failed",
            "error_type": type(error).__name__,
            "error": str(error),
        }
    print(f"{label} {result['status']}", file=sys.stderr, flush=True)
    return result, recovery


def main(baseline_path, structures, protocol_path, output, *, workers=1):
    if output.exists():
        raise FileExistsError(output)
    baseline_bytes = baseline_path.read_bytes()
    baseline_hash = sha256(baseline_bytes).hexdigest()
    protocol_bytes = protocol_path.read_bytes()
    protocol = json.loads(protocol_bytes)
    if (
        protocol["schema"] != 1
        or baseline_hash not in protocol["baseline_report_sha256s"]
    ):
        raise ValueError(
            "the spectral protocol must identify the pinned footprint report"
        )
    baseline = json.loads(baseline_bytes)
    criteria = baseline["protocol"]
    selected = set(protocol["case_ids"])
    jobs = [
        (row, structures, protocol, criteria)
        for row in baseline["results"]
        if row["case"]["id"] in selected
    ]
    if not jobs or workers < 1:
        raise ValueError(
            "supply a protocol with matching cases and a positive worker count"
        )
    if workers == 1:
        outcomes = tuple(map(_evaluate_case, jobs))
    else:
        with ProcessPoolExecutor(
            max_workers=min(workers, len(jobs)), mp_context=get_context("spawn")
        ) as pool:
            outcomes = tuple(pool.map(_evaluate_case, jobs))
    rows = [row for row, _ in outcomes]
    recoveries = {row["case"]: recovery for row, recovery in outcomes}
    report = {
        "schema": 1,
        "baseline_report_sha256": baseline_hash,
        "protocol_sha256": sha256(protocol_bytes).hexdigest(),
        "protocol": protocol,
        "elastnetmt": enm.__version__,
        "results": rows,
        "summary": asdict(
            summarize_recovery_panel(
                recoveries,
                methods=(_BASELINE, *_METHODS, *_METHODS.values()),
                baseline=_BASELINE,
                top_k=criteria["top_k"],
            )
        ),
    }
    with output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    return int(None in recoveries.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-report", type=Path, required=True)
    parser.add_argument("--structures", type=Path, required=True)
    parser.add_argument("--protocol", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--workers", type=int, default=1, help="maximum concurrent receptor cases"
    )
    args = parser.parse_args()
    raise SystemExit(
        main(
            args.baseline_report,
            args.structures,
            args.protocol,
            args.output,
            workers=args.workers,
        )
    )
