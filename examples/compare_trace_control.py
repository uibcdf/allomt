"""Does matching the ligand's added stiffness bring the receptor responses closer?"""

import argparse
import json
from math import isfinite, sqrt
from pathlib import Path

import compare_ligand_response as earlier
from scan_remote_pairs import _load

_PLAN = "eb4e4265ba6595c058c3ddbd51aa4a26db0ab64f9971cd823db3d28c0a058a3d"
_RECORD = "d3c9ccbc4bea200672dcb2bf81eac04a18a9b97f4d9d0f7a0e01dc2926cd105b"


def _inputs():
    study = _load("trace_control_protocol", _PLAN)
    if (study["source_protocol_sha256"], study["source_norms_sha256"]) != (
        earlier._PLAN,
        earlier._RECORD,
    ):
        raise ValueError("unexpected response study")
    return *earlier._inputs(), _load("trace_control_norms", _RECORD)


def _metrics(base, control, mobile, gap):
    """Split the squared gap even if one change vanishes and the cosine is undefined."""
    values = earlier._changes(base, control, mobile, gap)
    size = ((control - mobile) / base) ** 2
    return {
        "control_change_over_B": values["I_change_over_B"],
        "gap_over_B": values["gap_over_B"],
        "cosine": values["change_cosine"],
        "size_squared": size,
        "direction_squared": values["gap_over_B"] ** 2 - size,
    }


def _paired(original, matched, variances=None):
    base, i, mobile, gap_i = original
    t, gap_t = matched
    old = _metrics(base, i, mobile, gap_i)
    new = _metrics(base, t, mobile, gap_t)
    if variances is not None:
        vi, vt, vc = variances
        for result, value in ((old, vi), (new, vt)):
            result["width_ceiling"] = sqrt(max(vc / value, value / vc))
    delta = {
        k: new[k] - v if v is not None and new[k] is not None else None
        for k, v in old.items()
    }
    return {"C_change_over_B": mobile / base, "I": old, "T": new, "T_minus_I": delta}


def _gap_comparison(delta, tol):
    if abs(delta) <= tol:
        return "tie"
    return "smaller" if delta < 0 else "larger"


def _panel(pairs, scores, tol):
    """Take paired differences within each load before summarizing its panel."""
    reporter, *controls = scores
    counts = {"smaller": 0, "tie": 0, "larger": 0}
    for row in controls:
        counts[_gap_comparison(row["T_minus_I"]["gap_over_B"], tol)] += 1
    medians = {
        group: {
            k: earlier._summary([r[group][k] for r in controls])
            for k in reporter[group]
        }
        for group in ("I", "T", "T_minus_I")
    }
    return {
        "positions": pairs[0],
        "reporter": reporter,
        "gap": _gap_comparison(reporter["T_minus_I"]["gap_over_B"], tol),
        "control_gaps": counts,
        "control_median": {
            "C_change_over_B": earlier._summary(
                [r["C_change_over_B"] for r in controls]
            ),
            **medians,
        },
    }


def _comparison(reference, panels, original, matched, tol):
    increment = matched["added_trace"]
    edges = reference["internal_edges"]
    links = reference["cross_edges"]
    if not (
        edges > 0
        and 0 < increment <= links + tol
        and abs(increment - original["added_trace"]) <= tol
    ):
        raise ValueError("inconsistent stiffness budget")
    mobile = next(x["values"] for x in reference["C"] if x["weight"] == 1)
    axes = original["loads"], matched["loads"], reference["B"], reference["I"], mobile
    size = sum(len(p["pairs"]) for p in panels)
    if any(len(rows) != size for rows in axes):
        raise ValueError("inconsistent response coverage")
    rows = zip(*axes, strict=True)
    results = []
    for panel in panels:
        scores = []
        for pair in panel["pairs"]:
            old, new, vb, vi, vc = next(rows)
            if pair != old[:2] or pair != new[:2]:
                raise ValueError("inconsistent author pair")
            change, gap, vt = new[2:]
            if not (
                all(isfinite(v) and v > 0 for v in (vb, vi, vc, vt))
                and vi - tol <= vt <= vb + tol
                and vc <= vb + tol
            ):
                raise ValueError("inconsistent projected variance")
            # Both projected differences use the same two unit forces.
            if (
                abs(vb - vt) > sqrt(2) * change + tol
                or abs(vc - vt) > sqrt(2) * gap + tol
            ):
                raise ValueError("projection exceeds displacement bound")
            scores.append(_paired(old[2:6], [change, gap], (vi, vt, vc)))
        results.append(_panel(panel["pairs"], scores, tol))
    operator = _paired(original["operator"], matched["operator"])
    return {
        "internal_edges": edges,
        "I_increment_per_edge": links / edges,
        "T_increment_per_edge": increment / (2 * edges),
        "operator": operator,
        "operator_gap": _gap_comparison(operator["T_minus_I"]["gap_over_B"], tol),
        "panels": results,
    }


def _report(plan, previous, original, record):
    tol = plan["model"]["tolerance"]
    if (
        plan["distance_unit"] != "angstrom"
        or plan["model"]["unit"] != "dimensionless"
        or any(
            x["distance_unit"] != "angstrom" or x["unit"] != "dimensionless"
            for x in (previous, original, record)
        )
    ):
        raise ValueError("unexpected response units")
    if original["systems"].keys() != record["systems"].keys():
        raise ValueError("unexpected system coverage")
    systems = {}
    for name, spec in plan["systems"].items():
        earlier_maps = original["systems"][name]
        current = record["systems"][name]
        if earlier_maps.keys() != current.keys():
            raise ValueError("unexpected occupied maps")
        source = previous["systems"][name]
        maps = {}
        for alt in plan["locations"]:
            for item in source["comparisons"]:
                key = f"{item['last']}.{alt}.{item['cutoff']}"
                maps[key] = _comparison(
                    item["bound"][alt],
                    source["panels"],
                    earlier_maps[key],
                    current[key],
                    tol,
                )
        systems[name] = {"primary": f"{spec['last']}.A", "maps": maps}
    return {
        "protocol_sha256": _PLAN,
        "norms_sha256": _RECORD,
        "distance_unit": record["distance_unit"],
        "unit": record["unit"],
        "systems": systems,
        "experimental_values_used": False,
    }


def run(*, structures=None):
    """Replay both controls, optionally reconstructing all four models from PDBs."""
    plan, previous, original, record = _inputs()
    report = _report(plan, previous, original, record)
    if structures is not None:
        from _ligand_response import _check_norms, measure_trace_control

        rebuilt = measure_trace_control(plan, previous, original, structures)
        _check_norms(record, rebuilt, plan["model"]["tolerance"])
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
