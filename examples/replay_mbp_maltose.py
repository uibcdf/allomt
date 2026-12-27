"""Replay the maltose intervention in MBP with independent distance and binding evidence."""

import argparse
import json
from hashlib import sha256
from math import isclose, isfinite, log
from pathlib import Path
from statistics import median

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PLAN_SHA = "3e7a583e31de5ff7185bbe364bcf15710e0f5ae3defd392440dfef9182f56f38"
_OBS_SHA = "5c9b6e9fdf74325ce3540a7dac3256dc3df86fe61d2c1cec635c9e10d46e6d52"


def _pinned(kind, digest):
    raw = (_DATA / f"mbp_maltose_{kind}.json").read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"unexpected MBP {kind}")
    return json.loads(raw)


def _widths(sample):
    """Separate fitted distance distributions from uncertainty across samples."""
    for mean, sem, width, error, count in sample["values"]:
        if not (
            0 <= sem < mean
            and 0 <= error < width
            and count >= 1
            and isfinite(mean + width)
        ):
            raise ValueError("invalid distance or uncertainty")
    free, bound = sample["values"]
    shift = bound[0] - free[0]
    spread = free[1] + bound[1]
    return {
        "mean_shift_angstrom": shift,
        "mean_shift_sensitivity": [shift - spread, shift + spread],
        "log_width_ratio": log(bound[2] / free[2]),
        "sensitivity": [
            log((bound[2] - bound[3]) / (free[2] + free[3])),
            log((bound[2] + bound[3]) / (free[2] - free[3])),
        ],
    }


def _binding(plan, interface):
    experiment = plan["binding"]
    k0, k1 = experiment["Kd_nM"]
    if not (
        experiment["maltose_mM"] == [0, 1] and min(k0, k1) > 0 and isfinite(k0 + k1)
    ):
        raise ValueError("unexpected MCS2 binding series")
    expected = [
        (alt, d) for alt in ("A", "B") for d in plan["contacts"]["epitope_cutoffs"]
    ]
    if [(r["alternate"], r["cutoff"]) for r in interface] != expected:
        raise ValueError("incomplete MCS2 comparison")
    results = []
    for row in interface:
        chains = row["epitope"]
        if (
            set(chains) != {"H", "L"}
            or set(row["sugar_antibody_contacts"]) != {"H", "L"}
            or not all(chains.values())
            or not row["sugar_site"]
        ):
            raise ValueError("missing antibody or sugar footprint")
        epitope = set(chains["H"] + chains["L"])
        common = sorted(epitope.intersection(row["sugar_site"]))
        distance = row["distance_rmse"]
        if len(epitope - set(row["unmapped"])) < 3 or any(
            not isfinite(d) or d < 0 for d in distance.values()
        ):
            raise ValueError("incomplete mapped epitope")
        results.append(
            {
                **row,
                "overlap": common,
                "mapped_count": len(epitope - set(row["unmapped"])),
                "separate": not common
                and not any(row["sugar_antibody_contacts"].values()),
                "closer_after_binding": distance["1ANF"] < distance["1OMP"],
            }
        )
    return {
        "experiment": experiment,
        "Kd_free_over_bound": k0 / k1,
        "site_separate_in_all_checks": all(item["separate"] for item in results),
        "interface_checks": results,
    }


def _validate(plan, data):
    model = plan["model"]
    if plan["tmFRET"]["maltose_mM"] != [0, 10]:
        raise ValueError("unexpected tmFRET conditions")
    if (
        data["unit"] != model["unit"]
        or data["unit"] != "dimensionless"
        or data["distance_unit"] != "angstrom"
        or plan["tmFRET"]["unit"] != "angstrom"
    ):
        raise ValueError("unexpected units")
    if [row["cutoff"] for row in data["comparisons"]] != model["cutoffs_angstrom"]:
        raise ValueError("missing network cutoff")
    sequence = data["sequence"].split()
    if len(sequence) != 370 or [
        sequence[n - 1] for n in (233, 237, 295, 309, 322, 330, 340)
    ] != ["SER", "THR", "LYS", "GLU", "GLU", "MET", "TRP"]:
        raise ValueError("unexpected MBP map")
    limits = plan["controls"]
    direct = {n for n, count in data["sugar_contacts"] if count > 0}
    if not direct or len(direct) != len(data["sugar_contacts"]):
        raise ValueError("incomplete sugar contact profile")
    samples = plan["tmFRET"]["samples"]
    anchors = list(
        dict.fromkeys(tuple(p) for item in samples.values() for p in item["anchors"])
    )
    if [tuple(p["pairs"][0]) for p in data["matched"]] != anchors:
        raise ValueError("unexpected reporter identity")
    protected = {n for pair in anchors for n in pair}
    total = 0
    for group in data["matched"]:
        pairs = group["pairs"]
        total += len(pairs)
        controls = [n for pair in pairs[1:] for n in pair]
        if not (
            limits["minimum"] <= len(pairs) - 1 <= limits["limit"]
            and len(set(controls)) == len(controls)
            and not direct.intersection(controls)
            and all(
                1 <= n <= 370
                and min(abs(n - k) for k in protected) > limits["exclude_sequence"]
                for n in controls
            )
        ):
            raise ValueError("ineligible or reused control")
        reference = group["descriptors"][0]
        for pair, distances in zip(pairs, group["descriptors"], strict=True):
            if len(distances) != 3 or not all(isfinite(v) and v > 0 for v in distances):
                raise ValueError("invalid pair geometry")
            if pair != pairs[0] and (
                min(distances[1:]) <= max(model["cutoffs_angstrom"])
                or any(
                    abs(x - y) > limits["caliper_angstrom"] + 1e-6
                    for x, y in zip(distances, reference, strict=True)
                )
            ):
                raise ValueError("unmatched control")
    for row in data["comparisons"]:
        if [record["weight"] for record in row["C"]] != model["weights"]:
            raise ValueError("missing interface weight")
        if not set(row["carbon_footprint"]).issubset(row["footprint"]):
            raise ValueError("unexpected carbon footprint")
        vectors = [
            row["A"],
            row["B"],
            row["I"],
            row["carbon"],
            *(item["values"] for item in row["C"]),
        ]
        for vector in vectors:
            if len(vector) != total or not all(isfinite(x) and x > 0 for x in vector):
                raise ValueError("invalid distance variance")
        for group in data["matched"]:
            for (i, j), (_, a, b) in zip(
                group["pairs"], group["descriptors"], strict=True
            ):
                if any(
                    (n in row["footprint"]) != (d <= row["cutoff"])
                    for n, d in ((i, a), (j, b))
                ):
                    raise ValueError("network and clearance disagree")
        for after in vectors[2:]:
            if any(
                y > x + model["tolerance"] for x, y in zip(row["B"], after, strict=True)
            ):
                raise ValueError("unexpected increase at fixed coordinates")
    return direct


def _panel(sample, group, row, span, direct, tol):
    """Compare each alternative to A on the width scale and to B on variance."""
    i = span.start
    pair = group["pairs"][0]
    contacts = sorted(set(pair).intersection(direct.union(row["footprint"])))
    low, high = sample["sensitivity"]
    target = sample["log_width_ratio"]

    def ratio(v):
        return log(v[i] / row["A"][i]) / 2

    reference = {k: ratio(row[k]) for k in ("B", "I")}
    base = row["B"][span]

    def evaluate(values, direct_pair):
        prediction = ratio(values)
        decreases = [1 - y / x for x, y in zip(base, values[span], strict=True)]
        center = median(decreases[1:])
        # For two fixed predictions the difference in absolute errors
        # is monotone in the target. Its minimum is at an endpoint.
        gains = {
            k: min(abs(x - y) - abs(prediction - y) for y in (low, high))
            for k, x in reference.items()
        }
        return {
            "log_width_ratio": prediction,
            "absolute_error": abs(prediction - target),
            "minimum_gain": gains,
            "fractional_variance_drop": decreases[0],
            "control_median": center,
            "passes": None
            if direct_pair
            else min(gains.values()) > tol and decreases[0] > center + tol,
        }

    variants = [
        {"weight": c["weight"], **evaluate(c["values"], contacts)} for c in row["C"]
    ]
    nominal = next(c for c in variants if c["weight"] == 1)
    return {
        "cutoff": row["cutoff"],
        "direct": contacts,
        "baseline_log_width_ratios": reference,
        "baseline_errors": {k: abs(v - target) for k, v in reference.items()},
        "mobile": variants,
        "carbon": evaluate(
            row["carbon"], set(pair).intersection(direct.union(row["carbon_footprint"]))
        ),
        "passes": nominal["passes"],
    }


def _score(plan, data):
    direct = _validate(plan, data)
    model = plan["model"]
    spans = {}
    start = 0
    for group in data["matched"]:
        stop = start + len(group["pairs"])
        spans[tuple(group["pairs"][0])] = (group, slice(start, stop))
        start = stop
    experiments = {}
    for label, item in plan["tmFRET"]["samples"].items():
        summary = _widths(item)
        results = []
        for pair in item["anchors"]:
            group, span = spans[tuple(pair)]
            results.append(
                {
                    "pair": pair,
                    "crystal_shift_angstrom": group["descriptors"][0][0]
                    - group["free_distance"],
                    "controls": len(group["pairs"]) - 1,
                    "results": [
                        _panel(summary, group, row, span, direct, model["tolerance"])
                        for row in data["comparisons"]
                    ],
                }
            )
        experiments[label] = {**item, **summary, "proxies": results}
    decisions = [
        r["passes"]
        for proxy in experiments["HH"]["proxies"]
        for r in proxy["results"]
        if r["cutoff"] in model["primary"]
    ]
    return {
        "protocol_sha256": _PLAN_SHA,
        "observations_sha256": _OBS_SHA,
        "tmFRET": experiments,
        "tmFRET_conditions": {
            k: v for k, v in plan["tmFRET"].items() if k != "samples"
        },
        "roles": model["roles"],
        "primary": model["primary"],
        "criterion": plan["decision"],
        "primary_passes": None if None in decisions else all(decisions),
        "binding": _binding(plan, data["interface"]),
        "functional_mechanism": None,
    }


def _check(reference, observed, tol):
    if isinstance(reference, dict) and reference.keys() == observed.keys():
        for key in reference:
            _check(reference[key], observed[key], tol)
    elif isinstance(reference, list) and len(reference) == len(observed):
        for a, b in zip(reference, observed, strict=True):
            _check(a, b, tol)
    elif isinstance(reference, float) and isclose(
        reference, observed, abs_tol=tol, rel_tol=0
    ):
        return
    elif reference != observed:
        raise ValueError("MBP coordinate check failed")


def run(*, structures=None):
    """Replay both measurements. Optionally remeasure all three crystal structures."""
    plan = _pinned("protocol", _PLAN_SHA)
    data = _pinned("observations", _OBS_SHA)
    if structures is not None:
        from _mbp_maltose import measure

        _check(data, measure(plan, structures), plan["model"]["tolerance"])
    return _score(plan, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New report path")
    parser.add_argument(
        "--structures", type=Path, help="Verify 1OMP.pdb, 1ANF.pdb and 3PGF.pdb"
    )
    args = parser.parse_args()
    report = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, indent=2)
        stream.write("\n")
