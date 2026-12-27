"""Replay the A2A protein intervention with separately measured NECA competition."""

import argparse
import json
from hashlib import sha256
from math import isfinite
from pathlib import Path
from statistics import median

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PLAN_SHA = "7eece7605f1dcaa8d61085b059a488f43d28f6d2da6f4e5064086597b68860fc"
_OBS_SHA = "6f1d1ec3a38a9a2b9519af3ec7a7aed20fdfd7d2e77be747f21888014cd4db2e"
_REPORTERS = ("primary", "secondary")


def _pinned(kind, digest):
    raw = (_DATA / f"a2a_minigs_{kind}.json").read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"unexpected A2A {kind}")
    return json.loads(raw)


def _assay(binding):
    if (
        binding["mini_Gs_uM"] != [0, 25]
        or binding["NaCl_mM"] != 100
        or binding["experiments"] != 3
        or binding["replicates_per_experiment"] != 2
    ):
        raise ValueError("unexpected competition conditions")
    free, bound = binding["Ki_nM"]
    df, db = binding["reported_plus_minus_nM"]
    if not (0 <= df < free and 0 <= db < bound and isfinite(free + bound)):
        raise ValueError("invalid Ki or reported error")
    return {
        **binding,
        "Ki_without_over_with": free / bound,
        "ratio_sensitivity": [(free - df) / (bound + db), (free + df) / (bound - db)],
        "distance_variance_measured": False,
    }


def _positions(ranges):
    return {n for lo, hi in ranges for n in range(lo, hi + 1)}


def _maps(plan, data):
    selection = plan["selection"]
    maps = data["maps"]
    if [s["chains"] for s in maps] != selection["assemblies"]:
        raise ValueError("wrong receptor, NECA or mini-Gs assignment")
    axis = _positions(selection["common_receptor"])
    partner = _positions(selection["common_partner"])
    if (
        set.intersection(*(set(s["residues"]) for s in maps)) != axis
        or set(maps[1]["partner"]).intersection(maps[2]["partner"]) != partner
    ):
        raise ValueError("inconsistent common coverage")
    sequences = []
    for k, s in enumerate(maps):
        if (
            s["residues"] != sorted(set(s["residues"]))
            or s["partner"] != sorted(set(s["partner"]))
            or bool(s["partner"]) != bool(k)
        ):
            raise ValueError("ambiguous or missing protein map")
        seq = dict(zip(s["residues"], s["sequence"].split(), strict=True))
        if any(seq[int(n)] != aa for n, aa in plan["reporters"]["identities"].items()):
            raise ValueError("wrong reporter residue")
        sequences.append(seq)
    ref, left, right = sequences
    if any(left[n] != right[n] for n in left.keys() & right.keys()):
        raise ValueError("inconsistent receptor copies")
    differences = {str(n): [left[n], ref[n]] for n in axis if left[n] != ref[n]}
    if differences != selection["substitutions_in_reference"]:
        raise ValueError("unexpected construct differences")
    return axis


def _sites(plan, maps, axis):
    """Check all observed residues, including those absent from the common map."""
    blocked, sites = set(), {}
    reporters = plan["reporters"]
    anchors = {n for key in _REPORTERS for n in reporters[key]}
    limits = plan["contacts"]["cutoffs"]
    for s in maps:
        rows = s["contacts"]
        if [r["cutoff"] for r in rows] != limits:
            raise ValueError("incomplete contact thresholds")
        coupled = bool(s["partner"])
        minimum = s["closest_LG"]
        if coupled and (not isfinite(minimum) or minimum <= 0):
            raise ValueError("invalid inter-partner distance")
        previous = set()
        previous_g = set()
        checks = []
        for row in rows:
            pocket = set(row["RL"])
            surface = set(row["RG"]) if coupled else set()
            if (
                not anchors <= pocket
                or not previous <= pocket
                or not previous_g <= surface
                or not (pocket | surface) <= set(s["residues"])
                or (coupled and not surface)
            ):
                raise ValueError("incomplete interface coverage")
            blocked.update(pocket | surface)
            previous, previous_g = pocket, surface
            if coupled:
                count = row["LG"]
                if (
                    type(count) is not int
                    or count < 0
                    or bool(count) != (minimum <= row["cutoff"])
                ):
                    raise ValueError("inconsistent direct contact evidence")
                overlap = sorted(pocket & surface)
                checks.append(
                    {
                        "cutoff": row["cutoff"],
                        "agonist_site": len(pocket),
                        "protein_site": len(surface),
                        "outside_common_map": sorted((pocket | surface) - axis),
                        "overlap": overlap,
                        "direct_atom_pairs": count,
                        "separate": not overlap and not count,
                    }
                )
        if coupled:
            key = s["chains"][1] + s["chains"][3]
            sites[key] = {
                "receptor_nodes_observed": len(s["residues"]),
                "partner_nodes_observed": len(s["partner"]),
                "closest_angstrom": minimum,
                "checks": checks,
                "separate": all(c["separate"] for c in checks),
            }
    return sites, blocked


def _controls(plan, panels, axis, blocked):
    limits = plan["controls"]
    anchors = [plan["reporters"][k] for k in _REPORTERS]
    if [p["pairs"][0] for p in panels] != anchors:
        raise ValueError("unrecognized reporter")
    # The observation vectors start with both reporters, then both control panels.
    offset = len(anchors)
    spans = []
    for group in panels:
        count = len(group["pairs"]) - 1
        if (
            not limits["minimum"] <= count <= limits["limit"]
            or count > group["candidates"]
        ):
            raise ValueError("incorrect control count")
        used = set()
        if not 0 < group["reference_distance"] < float("inf"):
            raise ValueError("invalid reference distance")
        for i, (pair, geometry) in enumerate(
            zip(group["pairs"], group["geometry"], strict=True)
        ):
            if len(geometry) != 2 or any(
                len(d) != 3 or not all(isfinite(x) and x > 0 for x in d)
                for d in geometry
            ):
                raise ValueError("invalid geometry")
            if i == 0:
                continue
            if (
                len(pair) != 2
                or len(set(pair)) != 2
                or not axis.issuperset(pair)
                or used.intersection(pair)
                or blocked.intersection(pair)
                or min(abs(n - k) for n in pair for anchor in anchors for k in anchor)
                <= limits["exclude_sequence"]
            ):
                raise ValueError("ineligible control")
            used.update(pair)
            for measured, target in zip(geometry, group["geometry"][0], strict=True):
                if min(measured[1:]) <= max(plan["model"]["cutoffs_angstrom"]) or any(
                    abs(x - y) > limits["caliper_angstrom"] + 1e-6
                    for x, y in zip(measured, target, strict=True)
                ):
                    raise ValueError("unmatched control")
        spans.append(slice(offset, offset + count))
        offset += count
    return spans, offset


def _validate_rows(plan, data, copies, axis, total):
    model = plan["model"]
    rows = data["comparisons"]
    expected = [
        (d, c, v)
        for d in model["cutoffs_angstrom"]
        for c in copies
        for v in model["variants"]
    ]
    if [(r["cutoff"], r["copy"], r["variant"]) for r in rows] != expected:
        raise ValueError("missing model condition")
    reference = {}
    primary = {}
    for r in rows:
        sensitivity = r["variant"] != "primary"
        if [item["weight"] for item in r["C"]] != (
            [1] if sensitivity else model["weights"]
        ):
            raise ValueError("missing cross weight")
        vectors = [r["A"], r["B"], r["I"], *(item["values"] for item in r["C"])]
        if any(
            len(v) != total or any(not isfinite(x) or x <= 0 for x in v)
            for v in vectors
        ):
            raise ValueError("invalid variance vector")
        for v in vectors[2:]:
            if any(y > x + model["tolerance"] for x, y in zip(r["B"], v, strict=True)):
                raise ValueError("unexpected increase at fixed coordinates")
        key = (r["cutoff"], r["variant"] == "agonist")
        if reference.setdefault(key, r["A"]) != r["A"]:
            raise ValueError("changed agonist reference")
        footprint = set(r["footprint"])
        if (
            not footprint
            or not footprint <= axis
            or min(r["cross_edges"], r["internal_edges"]) < 1
        ):
            raise ValueError("invalid spring footprint")
        k = (r["cutoff"], r["copy"])
        if not sensitivity:
            primary[k] = r
        elif r["variant"] == "common":
            if (
                not footprint.issubset(primary[k]["footprint"])
                or r["B"] != primary[k]["B"]
            ):
                raise ValueError("changed receptor at matched coverage")
        elif any(
            r[key] != primary[k][key]
            for key in ("footprint", "cross_edges", "internal_edges")
        ):
            raise ValueError("NECA changed the protein interface")
        if r["variant"] != "common":
            for panel in data["matched"]:
                for pair, geometry in zip(
                    panel["pairs"], panel["geometry"], strict=True
                ):
                    near = geometry[copies.index(r["copy"])][1:]
                    if any(
                        (n in footprint) != (d <= r["cutoff"])
                        for n, d in zip(pair, near, strict=True)
                    ):
                        raise ValueError("inconsistent spring contact")


def _contrast(row, index, span, eligible, tol):
    a, b, implicit = (row[k][index] for k in ("A", "B", "I"))
    local = 1 - implicit / b
    variants = []
    for mobile in row["C"]:
        values = mobile["values"]
        drop = 1 - values[index] / b
        controls = [
            1 - y / x for x, y in zip(row["B"][span], values[span], strict=True)
        ]
        center = median(controls)
        variants.append(
            {
                "weight": mobile["weight"],
                "C_over_A": values[index] / a,
                "drop_from_B": drop,
                "median_control_drop": center,
                "controls_exceeded": sum(drop > x + tol for x in controls),
                "passes": drop > max(0, center, local) + tol if eligible else None,
            }
        )
    return {
        "B_over_A": b / a,
        "I_over_A": implicit / a,
        "implicit_drop": local,
        "mobile": variants,
        "passes": next(v["passes"] for v in variants if v["weight"] == 1),
    }


def _score(plan, data):
    model = plan["model"]
    if (
        data["unit"] != model["unit"]
        or data["unit"] != "dimensionless"
        or data["distance_unit"] != plan["contacts"]["unit"]
        or data["distance_unit"] != "angstrom"
    ):
        raise ValueError("inconsistent units")
    axis = _maps(plan, data)
    sites, blocked = _sites(plan, data["maps"], axis)
    spans, total = _controls(plan, data["matched"], axis, blocked)
    copies = list(sites)
    _validate_rows(plan, data, copies, axis, total)
    reporters = {}
    for i, name in enumerate(_REPORTERS):
        panel = data["matched"][i]
        pair = panel["pairs"][0]
        results = []
        for row in data["comparisons"]:
            key = row["copy"]
            direct = sorted(set(pair).intersection(row["footprint"]))
            ok = sites[key]["separate"] and not direct
            results.append(
                {
                    "copy": key,
                    "cutoff": row["cutoff"],
                    "variant": row["variant"],
                    "direct": direct,
                    **_contrast(row, i, spans[i], ok, model["tolerance"]),
                }
            )
        decisions = {}
        for variant in model["variants"]:
            flags = [r["passes"] for r in results if r["variant"] == variant]
            decisions[variant] = None if None in flags else all(flags)
        reporters[name] = {
            "pair": pair,
            "controls": len(panel["pairs"]) - 1,
            "crystal_shift_angstrom": {
                k: panel["geometry"][0][j][0] - panel["reference_distance"]
                for j, k in enumerate(copies)
            },
            "results": results,
            "passes_by_variant": decisions,
        }
    return {
        "protocol_sha256": _PLAN_SHA,
        "observations_sha256": _OBS_SHA,
        "common_receptor_nodes": len(axis),
        "common_partner_nodes": len(_positions(plan["selection"]["common_partner"])),
        "sites": sites,
        "binding": _assay(plan["binding"]),
        "roles": model["roles"],
        "variants": model["variants"],
        "reporters": reporters,
        "criterion": plan["decision"],
        "primary_passes": reporters["primary"]["passes_by_variant"]["primary"],
        "functional_mechanism": None,
    }


def _check(expected, measured, tol):
    if (
        isinstance(expected, dict)
        and isinstance(measured, dict)
        and expected.keys() == measured.keys()
    ):
        for key in expected:
            _check(expected[key], measured[key], tol)
    elif (
        isinstance(expected, list)
        and isinstance(measured, list)
        and len(expected) == len(measured)
    ):
        for a, b in zip(expected, measured, strict=True):
            _check(a, b, tol)
    elif (
        isinstance(expected, float)
        and type(measured) in (int, float)
        and abs(expected - measured) <= tol
    ):
        return
    elif type(expected) is not type(measured) or expected != measured:
        raise ValueError("A2A coordinate check failed")


def run(*, structures=None):
    """Optionally verify every frozen observation against the supplied mmCIF files."""
    plan = _pinned("protocol", _PLAN_SHA)
    data = _pinned("observations", _OBS_SHA)
    if structures is not None:
        from _a2a_minigs import measure

        _check(data, measure(plan, structures), plan["model"]["tolerance"])
    return _score(plan, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New report path")
    parser.add_argument("--structures", type=Path, help="Verify 2YDV.cif and 5G53.cif")
    args = parser.parse_args()
    report = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, indent=2)
        stream.write("\n")
