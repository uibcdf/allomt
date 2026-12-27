"""Compare receptor responses to reinforcement and a mobile ligand in AlloMT #52."""

import argparse
import json
from math import isfinite
from pathlib import Path
from statistics import median

from scan_remote_pairs import _load

_PLAN = "c1b46f1133661bba169a4694a6262bdecc28bac15b9acc370a5f8126802f7c7a"
_RECORD = "05cb0cc7a6179525746d6d790dfc3d9f413337172376ccbde3503382b676fab6"


def _inputs():
    study = _load("ligand_response_protocol", _PLAN)
    plan = _load("remote_reporters_protocol", study["source_protocol_sha256"])
    previous = _load("remote_reporters_mechanics", study["source_mechanics_sha256"])
    return plan, previous, _load("ligand_response_norms", _RECORD)


def _changes(base, reinforced, mobile, gap):
    """Norms of B, I-B, C-B and C-I in a common receptor frame."""
    if (
        not all(isfinite(x) and x >= 0 for x in (base, reinforced, mobile, gap))
        or base == 0
    ):
        raise ValueError("invalid response norms")
    if not abs(reinforced - mobile) <= gap <= reinforced + mobile:
        raise ValueError("inconsistent difference norms")
    cosine = None
    if reinforced and mobile:
        cosine = (reinforced**2 + mobile**2 - gap**2) / (2 * reinforced * mobile)
    return {
        "I_change_over_B": reinforced / base,
        "C_change_over_B": mobile / base,
        "gap_over_B": gap / base,
        "change_cosine": cosine,
    }


def _load_metrics(norms, extension):
    base, reinforced, mobile, gap, other, remote = norms
    result = _changes(base, reinforced, mobile, gap)
    # Only the two endpoints enter f. Their squared norm must accommodate
    # the projection onto f / sqrt(2) as well as any transverse motion.
    if not (0 <= remote <= other <= gap and extension**2 / 2 + other**2 <= gap**2):
        raise ValueError("inconsistent projection or site norms")
    return {
        **result,
        "visible_fraction": (extension / gap) ** 2 / 2 if gap else None,
        "other_fraction": (other / gap) ** 2 if gap else None,
        "other_remote_fraction": (remote / gap) ** 2 if gap else None,
    }


def _summary(values):
    return median(values) if None not in values else None


def _panel_results(panels, rows, reference):
    mobile = next(x["values"] for x in reference["C"] if x["weight"] == 1)
    size = sum(len(panel["pairs"]) for panel in panels)
    if any(len(axis) != size for axis in (rows, reference["I"], mobile)):
        raise ValueError("unexpected number of response rows")
    measurements = zip(rows, reference["I"], mobile, strict=True)
    results = []
    for panel in panels:
        scores = []
        for pair in panel["pairs"]:
            row, vi, vc = next(measurements)
            if row[:2] != pair:
                raise ValueError("unexpected author pair")
            scores.append(_load_metrics(row[2:], vc - vi))
        reporter, *controls = scores
        results.append(
            {
                "positions": panel["pairs"][0],
                "reporter": reporter,
                "controls": len(controls),
                "control_median": {
                    k: _summary([v[k] for v in controls]) for k in reporter
                },
            }
        )
    return results


def _report(plan, previous, record):
    if (
        plan["distance_unit"] != "angstrom"
        or plan["model"]["unit"] != "dimensionless"
        or any(
            x["distance_unit"] != "angstrom" or x["unit"] != "dimensionless"
            for x in (record, previous)
        )
    ):
        raise ValueError("inconsistent response units")
    if plan["systems"].keys() != record["systems"].keys():
        raise ValueError("unexpected system coverage")
    systems = {}
    for name, spec in plan["systems"].items():
        source = previous["systems"][name]
        coordinates = {
            f"{item['last']}.{alt}.{item['cutoff']}": item["bound"][alt]
            for alt in plan["locations"]
            for item in source["comparisons"]
        }
        data = record["systems"][name]
        if coordinates.keys() != data.keys():
            raise ValueError("unexpected occupied maps")
        maps = {}
        for key, reference in coordinates.items():
            row = data[key]
            fraction = row["added_trace"] / reference["cross_edges"]
            if not 0 <= fraction <= 1:
                raise ValueError("unexpected relaxed trace")
            maps[key] = {
                "cross_edges": reference["cross_edges"],
                "relaxed_over_fixed_trace": fraction,
                "operator": _changes(*row["operator"]),
                "panels": _panel_results(source["panels"], row["loads"], reference),
            }
        systems[name] = {"primary": f"{spec['last']}.A", "maps": maps}

    return {
        "protocol_sha256": _PLAN,
        "norms_sha256": _RECORD,
        "unit": record["unit"],
        "distance_unit": record["distance_unit"],
        "systems": systems,
        "experimental_values_used": False,
    }


def run(*, structures=None):
    """Replay the stored norms, optionally checking each against the PDB files."""
    plan, previous, record = _inputs()
    report = _report(plan, previous, record)
    if structures is not None:
        from _ligand_response import verify

        verify(plan, previous, record, structures)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures", type=Path, help="Verify against the #50 PDB files"
    )
    args = parser.parse_args()
    result = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write("\n")
