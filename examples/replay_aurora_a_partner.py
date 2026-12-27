"""Replay the first peptide calibration of the explicit-partner study (#41)."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from math import isclose, isfinite
from pathlib import Path
from statistics import median

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PLAN_SHA = "1853e377e974b152d4d350fd3a6ee5287a75aa6dd3fefb89afd5e863b445cf95"
_OBS_SHA = "595fed8dd5fe449843d62273acba886e258031a5a8b23c4d7ad1d95c20991c1d"


def _pinned(kind, digest):
    data = (_DATA / f"aurora_a_partner_{kind}.json").read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"unexpected {kind} for the peptide comparison")
    return json.loads(data)


def _check_controls(controls, tolerance):
    for name, relative, raw in (
        ("path", 2, 5 / 9),
        ("pendant", 2, 7 / 8),
        ("bridge", 1, 5 / 16),
    ):
        observed = controls[name]
        if not (
            isclose(observed["relative"][0], relative, abs_tol=tolerance, rel_tol=0)
            and isclose(observed["raw"][0][1], raw, abs_tol=tolerance, rel_tol=0)
        ):
            raise ValueError(f"failed {name} control")
    if any(
        abs(x - y) > tolerance
        for x, y in zip(
            controls["path"]["common"][0], controls["pendant"]["common"][0], strict=True
        )
    ):
        raise ValueError("pendant changed the receptor reference")


def _validate(plan, data):
    """Check the map, physical units and independence of control endpoints."""
    model = plan["model"]
    if (
        plan["contact"]["unit"] != "angstrom"
        or data["heavy_contacts"]["cutoff"] != plan["contact"]
        or data["unit"] != "dimensionless"
        or model["unit"] != data["unit"]
        or any(
            x["unit"] != "angstrom"
            for x in (model["cutoffs"], plan["matching"], data["geometry"])
        )
    ):
        raise ValueError("expected angstrom distances and dimensionless GNM values")
    if [row["cutoff"] for row in data["comparisons"]] != [
        {"value": d, "unit": "angstrom"} for d in model["cutoffs"]["values"]
    ]:
        raise ValueError("missing or incompatible cutoff")
    _check_controls(data["controls"], model["tolerance"])
    a = data["maps"]["1OL7"]["A"]
    b = data["maps"]["1OL5"]["A"]
    partner = data["maps"]["1OL5"]["B"]
    left, right = plan["receptor"]["common"]
    if (
        [r[:2] for r in a] != [r[:2] for r in b]
        or [r[0] for r in a] != list(range(left, right + 1))
        or [r[0] for r in a if r[1] == "TPO"] != plan["receptor"]["TPO"]
        or [r[0] for r in partner]
        != [
            i for low, high in plan["peptide"]["observed"] for i in range(low, high + 1)
        ]
    ):
        raise ValueError("unexpected receptor or peptide map")
    for axis in (a, b + partner):
        if any(len({r[k] for r in axis}) != len(axis) for k in (2, 3, 4)):
            raise ValueError("duplicate source identity")
    geometry = data["geometry"]
    pairs = geometry["pairs"]
    if pairs[:2] != [plan["reporters"][key] for key in ("primary", "pilot")]:
        raise ValueError("unexpected reporter pair or order")
    limits = plan["matching"]
    control_nodes = [i for pair in pairs[2:] for i in pair]
    if (
        not limits["minimum"] <= len(pairs) - 2 <= limits["limit"]
        or len(set(control_nodes)) != len(control_nodes)
        or any(
            not left <= i <= right
            or min(abs(i - n) for n in pairs[0]) <= limits["exclude_within_sequence"]
            for i in control_nodes
        )
    ):
        raise ValueError("missing, reused or ineligible control")
    if any(
        len(vector) != 3 or any(not isfinite(d) or d <= 0 for d in vector)
        for vector in geometry["distances"]
    ):
        raise ValueError("invalid distance descriptors")
    target = geometry["distances"][0]
    for pair, distances in zip(pairs[2:], geometry["distances"][2:], strict=True):
        if min(distances[1:]) <= max(model["cutoffs"]["values"]) or any(
            abs(v - d) > limits["max_error_each"]
            for v, d in zip(distances, target, strict=True)
        ):
            raise ValueError(f"control outside distance limits {pair}")


def _point(a, b, implicit, c):
    return {
        "B_minus_A": b - a,
        "I_minus_A": implicit - a,
        "C_minus_A": c - a,
        "I_minus_B": implicit - b,
        "C_minus_B": c - b,
        "implicit_decrease": (b - implicit) / b,
        "mobile_decrease": (b - c) / b,
    }


def _panel(row, data, plan):
    """Test the primary reporter at equal added weight and retain all sensitivities."""
    pairs = data["geometry"]["pairs"]
    tol = plan["model"]["tolerance"]
    if (
        not {"A", "B", "I", "C"} <= row.keys()
        or [x["cross_weight"] for x in row["C"]] != plan["model"]["cross_weights"]
    ):
        raise ValueError("missing state or interface weight")
    for model in [row["A"], row["B"], row["I"], *row["C"]]:
        values = model["relative"]
        if len(values) != len(pairs) or any(not isfinite(v) or v <= 0 for v in values):
            raise ValueError("incomplete or invalid relative fluctuations")
    source = data["maps"]["1OL5"]
    links = []
    for i, j in row["edges"]["cross_nodes"]:
        if not (0 <= i < len(source["A"]) and 0 <= j < len(source["B"])):
            raise ValueError("unmapped interface edge")
        links.append((source["A"][i][0], source["B"][j][0]))
    if not links or len(set(links)) != len(links):
        raise ValueError("missing or duplicate interface edge")
    footprint = {i for i, _ in links}
    interface = footprint | {
        i for i, _, _ in data["heavy_contacts"]["residue_pair_counts"]
    }
    if any(interface.intersection(pair) for pair in pairs[2:]):
        raise ValueError("control touches TPX2")
    direct = [sorted(interface.intersection(pair)) for pair in pairs[:2]]
    results = []
    for c in row["C"]:
        contrasts = [
            _point(*values)
            for values in zip(
                row["A"]["relative"],
                row["B"]["relative"],
                row["I"]["relative"],
                c["relative"],
                strict=True,
            )
        ]
        if any(x["C_minus_B"] > tol or x["I_minus_B"] > tol for x in contrasts):
            raise ValueError("unexpected increase at fixed receptor geometry")
        decreases = [x["mobile_decrease"] for x in contrasts[2:]]
        target = contrasts[0]["mobile_decrease"]
        middle = median(decreases)
        results.append(
            {
                "cross_weight": c["cross_weight"],
                "contrasts": contrasts,
                "control_median": middle,
                "controls_below_primary": sum(target > v + tol for v in decreases),
                "exceeds_median": target > middle + tol,
                "exceeds_implicit": target > contrasts[0]["implicit_decrease"] + tol
                if c["cross_weight"] == 1
                else None,
            }
        )
    unit = next(item for item in results if item["cross_weight"] == 1)
    counts = Counter(j for _, j in links)
    return {
        "cutoff": row["cutoff"],
        "receptor_residues_in_contact": len(footprint),
        "peptide_residues_in_contact": len(counts),
        "edges_by_peptide_segment": [
            sum(counts[j] for j in range(lo, hi + 1))
            for lo, hi in plan["peptide"]["observed"]
        ],
        "direct_reporter_contacts": {"primary": direct[0], "pilot": direct[1]},
        "by_weight": results,
        "passes_both_controls": None
        if direct[0]
        else unit["exceeds_median"] and unit["exceeds_implicit"],
    }


def _score(plan, data):
    _validate(plan, data)
    panels = [_panel(row, data, plan) for row in data["comparisons"]]
    decisions = [row["passes_both_controls"] for row in panels]
    return {
        "protocol_sha256": _PLAN_SHA,
        "observations_sha256": _OBS_SHA,
        "roles": plan["roles"],
        "structures": plan["sources"],
        "reporters": plan["reporters"],
        "geometry": data["geometry"],
        "unit": data["unit"],
        "heavy_atom_cutoff": plan["contact"],
        "heavy_atom_pairs": sum(
            c for _, _, c in data["heavy_contacts"]["residue_pair_counts"]
        ),
        "heavy_residue_pairs": len(data["heavy_contacts"]["residue_pair_counts"]),
        "panels": panels,
        "mechanical_criterion": None if None in decisions else all(decisions),
        "functional_evidence": plan["functional_evidence"],
        "independent_functional_support": None,
    }


def run(*, structures=None):
    """Recompute all contrasts, optionally remeasuring the pinned coordinates."""
    plan = _pinned("protocol", _PLAN_SHA)
    data = _pinned("observations", _OBS_SHA)
    if structures is not None:
        from _aurora_a_partner import measure

        if measure(plan, structures) != data:
            raise ValueError("coordinate or network observations changed")
    return _score(plan, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures",
        type=Path,
        help="Check the 1OL7 and 1OL5 coordinate files using the study providers",
    )
    args = parser.parse_args()
    result = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write("\n")
