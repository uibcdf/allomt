"""Forecast the MBP 322–278 width ratio without loading any experimental result."""

import argparse
import json
from hashlib import sha256
from math import isfinite, log, sqrt
from pathlib import Path
from statistics import median

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PLAN = "ba8dd8e35305fb4a93cf14f7c2e5d86f8a0bba2126b51c9cc70f0708c9d0e791"
_MODEL = "ea77244034ec7805fd18c4d5ddb1cfe4aaaf6f8d9803a245c7f689f138e6f30c"


def _load(name, digest):
    raw = (_DATA / f"mbp_probe_{name}.json").read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"unexpected MBP probe {name}")
    return json.loads(raw)


def _width_ratio(variance_ratio, fraction):
    """Assume independent label variance that stays constant across conditions."""
    if not (0 < fraction <= 1 and isfinite(variance_ratio) and variance_ratio > 0):
        raise ValueError("invalid backbone fraction or variance ratio")
    return sqrt((1 - fraction) + fraction * variance_ratio)


def _ceiling(ratio, baselines):
    """Largest simultaneous log error reduction, reached at the forecast itself."""
    return min(abs(log(ratio) - log(x)) for x in baselines.values())


def _validate(plan, data):
    model = plan["model"]
    if data["unit"] != model["unit"] or data["distance_unit"] != "angstrom":
        raise ValueError("unexpected units")
    panel = data["matched"]
    pair = panel["pairs"][0]
    for item in plan["tmFRET"]["samples"].values():
        if item["anchors"] != [pair]:
            raise ValueError("wrong reporter pair")
    excluded = plan["tmFRET"]["contact_control"]["pair"]
    anchors = pair + excluded
    clearances = dict(data["clearances"])
    if (
        list(clearances) != anchors
        or panel["descriptors"][0][1:] != [clearances[n] for n in pair]
        or not all(isfinite(d) and d > 0 for d in clearances.values())
    ):
        raise ValueError("inconsistent reporter distances")
    direct = set(data["contacts"])
    limits = plan["controls"]
    controls = panel["pairs"][1:]
    used = [n for p in controls for n in p]
    if not (
        direct
        and limits["minimum"] <= len(controls) <= limits["limit"]
        and len(used) == len(set(used)) == 2 * len(controls)
        and not direct.intersection(used)
        and all(
            1 <= n <= 370
            and min(abs(n - k) for k in anchors) > limits["exclude_sequence"]
            for n in used
        )
    ):
        raise ValueError("invalid matched controls")
    for i, (p, descriptor) in enumerate(
        zip(panel["pairs"], panel["descriptors"], strict=True)
    ):
        if (
            len(p) != 2
            or len(descriptor) != 3
            or any(not isfinite(d) or d <= 0 for d in descriptor)
        ):
            raise ValueError("invalid pair geometry")
        if i and (
            min(descriptor[1:]) <= max(model["cutoffs_angstrom"])
            or any(
                abs(d - t) > limits["caliper_angstrom"] + 1.0e-6
                for d, t in zip(descriptor, panel["descriptors"][0], strict=True)
            )
        ):
            raise ValueError("unmatched pair")
    if [r["cutoff"] for r in data["comparisons"]] != model["cutoffs_angstrom"]:
        raise ValueError("missing network cutoff")
    for r in data["comparisons"]:
        if [v["weight"] for v in r["C"]] != model["weights"]:
            raise ValueError("missing weight")
        footprint = set(r["footprint"])
        if (
            not footprint
            or not set(r["carbon_footprint"]) <= footprint
            or footprint.intersection(used)
            or any(
                (n in footprint) != (d <= r["cutoff"]) for n, d in clearances.items()
            )
        ):
            raise ValueError("inconsistent network contacts")
        vectors = [r["A"], r["B"], r["I"], r["carbon"], *(v["values"] for v in r["C"])]
        for v in vectors:
            if len(v) != len(panel["pairs"]) or not all(
                isfinite(x) and x > 0 for x in v
            ):
                raise ValueError("invalid projected variance")
        for v in vectors[2:]:
            if any(y > x + model["tolerance"] for x, y in zip(r["B"], v, strict=True)):
                raise ValueError("increase at fixed coordinates")


def _estimate(row, values, fraction, weight, plan):
    a = row["A"][0]
    baselines = {k: _width_ratio(row[k][0] / a, fraction) for k in ("B", "I")}
    baselines["unchanged"] = 1.0
    ratio = _width_ratio(values[0] / a, fraction)
    drops = [1 - y / x for x, y in zip(row["B"], values, strict=True)]
    center = median(drops[1:])
    ceiling = _ceiling(ratio, baselines)
    return {
        "weight": weight,
        "fraction": fraction,
        "width_ratio": ratio,
        "baselines": baselines,
        "max_log_gain": ceiling,
        "gain_possible": ceiling >= log(plan["decision"]["min_gain_factor"]),
        "drop": drops[0],
        "matched_median": center,
        "above_median": drops[0] > center + plan["model"]["tolerance"],
    }


def _forecast(plan, data):
    _validate(plan, data)
    panel = data["matched"]
    mapping = plan["mapping"]
    pair = panel["pairs"][0]
    excluded = plan["tmFRET"]["contact_control"]["pair"]
    predictions = []
    for row in data["comparisons"]:
        direct = set(data["contacts"]).union(row["footprint"])
        variants = []
        for mobile in row["C"]:
            fractions = [mapping["primary_fraction"]]
            if mobile["weight"] == 1:
                fractions.extend(mapping["other_fractions"])
            for f in fractions:
                variants.append(
                    _estimate(row, mobile["values"], f, mobile["weight"], plan)
                )
        variants.append(
            _estimate(row, row["carbon"], mapping["primary_fraction"], "carbon", plan)
        )
        nominal = next(
            v
            for v in variants
            if v["weight"] == 1 and v["fraction"] == mapping["primary_fraction"]
        )
        predictions.append(
            {
                "cutoff": row["cutoff"],
                "direct": sorted(direct.intersection(pair)),
                "contact_control_direct": sorted(direct.intersection(excluded)),
                "nominal": nominal,
                "sensitivities": [v for v in variants if v is not nominal],
            }
        )
    return {
        "protocol_sha256": _PLAN,
        "measurements_sha256": _MODEL,
        "pair": pair,
        "contact_control": excluded,
        "clearances": data["clearances"],
        "controls": len(panel["pairs"]) - 1,
        "conditions_mM": plan["tmFRET"]["maltose_mM"],
        "samples": plan["tmFRET"]["samples"],
        "decision": plan["decision"],
        "forecasts": predictions,
    }


def run(*, structures=None):
    """Rebuild the recorded forecast. Optionally check the inputs on both structures."""
    plan = _load("protocol", _PLAN)
    data = _load("mechanics", _MODEL)
    if structures is not None:
        from _mbp_probe import measure
        from replay_mbp_maltose import _check

        _check(data, measure(plan, structures), plan["model"]["tolerance"])
    return _forecast(plan, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New forecast path")
    parser.add_argument("--structures", type=Path, help="Verify 1OMP.pdb and 1ANF.pdb")
    args = parser.parse_args()
    result = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write("\n")
