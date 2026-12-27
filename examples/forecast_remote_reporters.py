"""Test the remote reporter predictions without opening experimental responses."""

import argparse
import json
from hashlib import sha256
from itertools import product
from math import exp, isfinite, log
from pathlib import Path

from forecast_mbp_probe import _estimate

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PLAN = "a52b64d317e3d677782a0572e088bdfdf3dcdae871e1e3d4e541b612b8917b83"
_INPUT = "e7c7fd12f8da24c508d730a631030aed44819ee6510d17be2e94bc4ecec01de9"


def _load(name, digest):
    raw = (_DATA / f"remote_reporters_{name}.json").read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"unexpected reporter {name}")
    return json.loads(raw)


def _interval(estimates, decision):
    """Intersect the observations allowed by every error and gain comparison."""
    error = log(decision["max_error_factor"])
    gain = log(decision["min_gain_factor"])
    if not estimates or not (error >= 0 and gain > 0):
        raise ValueError("expected predictions and positive gain")
    lower, upper = -float("inf"), float("inf")
    for row in estimates:
        c = log(row["width_ratio"])
        lower, upper = max(lower, c - error), min(upper, c + error)
        for ratio in row["baselines"].values():
            b = log(ratio)
            if abs(b - c) < gain:
                return None
            # On the side towards the baseline, absolute error gain
            # falls twice as fast as distance from the prediction.
            if b > c:
                upper = min(upper, (b + c - gain) / 2)
            else:
                lower = max(lower, (b + c + gain) / 2)
        if lower > upper:
            return None
    return [exp(lower), exp(upper)]


def _verdict(estimates, decision):
    interval = _interval(estimates, decision)
    above = sum(item["above_median"] for item in estimates)
    return {
        "comparisons": len(estimates),
        "above_median": above,
        "gain_possible": sum(item["gain_possible"] for item in estimates),
        "common_width_ratio": interval,
        "possible": interval is not None and above == len(estimates),
    }


def _check_panel(plan, spec, panel, blocked):
    limits = plan["controls"]
    pairs = panel["pairs"]
    if not limits["minimum"] <= len(pairs) - 1 <= limits["limit"]:
        raise ValueError("unexpected number of controls")
    used = set()
    end = min(last for _, last in spec["references"])
    target = panel["descriptors"][0]
    for pair, desc in zip(pairs, panel["descriptors"], strict=True):
        if len(desc) != 3 or not all(isfinite(x) and x > 0 for x in desc):
            raise ValueError("invalid distance descriptor")
        if len(set(pair)) != 2 or blocked.intersection(pair) or used.intersection(pair):
            raise ValueError("direct or reused position")
        if any(n < spec["first"] or n > end for n in pair):
            raise ValueError("missing position")
        if any(
            abs(x - y) > limits["caliper_angstrom"]
            for x, y in zip(desc, target, strict=True)
        ):
            raise ValueError("unmatched control")
        if used and any(
            abs(n - int(m)) <= limits["exclude_sequence"]
            for m in spec["anchors"]
            for n in pair
        ):
            raise ValueError("control in reporter neighbourhood")
        used.update(pair)


def _estimates(plan, spec, data, span, weight=1, fraction=1):
    primary = []
    all_rows = []
    locations = plan["locations"]
    for item in data["comparisons"]:
        cutoff = item["cutoff"]
        last = item["last"]
        expected = {
            f"{chain}.{alt}"
            for chain, end in spec["references"]
            if end == last
            for alt in locations
        }
        if item["free"].keys() != expected or item["bound"].keys() != set(locations):
            raise ValueError("incomplete coordinate panel")
        for ref, alt in product(item["free"], locations):
            row = item["bound"][alt]
            if (
                row["cutoff"] != cutoff
                or [x["weight"] for x in row["C"]] != plan["model"]["weights"]
            ):
                raise ValueError("inconsistent network comparison")
            mobile = next(x["values"][span] for x in row["C"] if x["weight"] == weight)
            values = {
                "A": item["free"][ref][span],
                "B": row["B"][span],
                "I": row["I"][span],
            }
            for vector in [*values.values(), mobile]:
                if len(vector) != span.stop - span.start or not all(
                    isfinite(v) and v > 0 for v in vector
                ):
                    raise ValueError("invalid projected variance")
            for vector in (values["I"], mobile):
                if any(
                    v > b + plan["model"]["tolerance"]
                    for b, v in zip(values["B"], vector, strict=True)
                ):
                    raise ValueError("variance increased at fixed geometry")
            estimate = _estimate(values, mobile, fraction, weight, plan)
            all_rows.append(
                {
                    "cutoff": cutoff,
                    "last": last,
                    "reference": ref,
                    "bound": alt,
                    **estimate,
                }
            )
            chain, end = spec["references"][0]
            if last == end and ref == f"{chain}.A" and alt == "A":
                primary.append(all_rows[-1])
    return primary, all_rows


def _assess(plan, spec, data, span):
    mapping = plan["mapping"]
    primary, all_rows = _estimates(
        plan, spec, data, span, fraction=mapping["primary_fraction"]
    )
    options = [(w, 1) for w in plan["model"]["weights"] if w != 1]
    options.extend((1, f) for f in mapping["other_fractions"])
    sensitivity = []
    for weight, fraction in options:
        first, rows = _estimates(plan, spec, data, span, weight, fraction)
        sensitivity.append(
            {
                "weight": weight,
                "fraction": fraction,
                "primary": _verdict(first, plan["decision"]),
                "all_coordinates": _verdict(rows, plan["decision"]),
            }
        )
    # With common independent probe variance and unit cross weight,
    # every C/I distance in log space is largest at backbone fraction 1.
    separation = max(
        abs(log(r["width_ratio"]) - log(r["baselines"]["I"])) for r in all_rows
    )
    return {
        "primary": _verdict(primary, plan["decision"]),
        "all_coordinates": _verdict(all_rows, plan["decision"]),
        "max_gain_factor_against_I": exp(separation),
        "primary_estimates": primary,
        "sensitivity": sensitivity,
    }


def _system(plan, spec, data):
    geometry = data["geometry"]
    if geometry.keys() != set(plan["locations"]):
        raise ValueError("missing coordinate alternative")
    blocked = set()
    for row in geometry.values():
        blocked.update(row["contacts"] + row["springs"])
        if row["clearance"].keys() != spec["anchors"].keys() or any(
            not 0 < d < float("inf")
            or (d <= max(plan["model"]["cutoffs_angstrom"]))
            != (int(n) in row["springs"])
            for n, d in row["clearance"].items()
        ):
            raise ValueError("inconsistent direct edges")
    retained = [pair for pair in spec["pairs"] if not blocked.intersection(pair)]
    if retained != [p["pairs"][0] for p in data["panels"]]:
        raise ValueError("unexpected reporter selection")
    expected = list(
        product(
            dict.fromkeys(end for _, end in spec["references"]),
            plan["model"]["cutoffs_angstrom"],
        )
    )
    if [(row["last"], row["cutoff"]) for row in data["comparisons"]] != expected:
        raise ValueError("missing comparison")

    results = []
    start = 0
    for panel in data["panels"]:
        _check_panel(plan, spec, panel, blocked)
        pair, *controls = panel["pairs"]
        stop = start + len(panel["pairs"])
        results.append(
            {
                "positions": pair,
                "controls": controls,
                **_assess(plan, spec, data, slice(start, stop)),
            }
        )
        start = stop
    return {
        "clearances": {key: g["clearance"] for key, g in geometry.items()},
        "excluded": [
            {"positions": p, "direct_positions": sorted(blocked.intersection(p))}
            for p in spec["pairs"]
            if blocked.intersection(p)
        ],
        "remote": results,
    }


def _report(plan, data):
    if (
        data["distance_unit"] != plan["distance_unit"]
        or data["distance_unit"] != "angstrom"
        or data["unit"] != plan["model"]["unit"]
        or data["unit"] != "dimensionless"
    ):
        raise ValueError("unexpected measurement unit")
    return {
        "protocol_sha256": _PLAN,
        "mechanics_sha256": _INPUT,
        "distance_unit": data["distance_unit"],
        "unit": data["unit"],
        "decision": plan["decision"],
        "experimental_values_used": False,
        "systems": {
            name: _system(plan, spec, data["systems"][name])
            for name, spec in plan["systems"].items()
        },
    }


def run(*, structures=None):
    """Replay the fixed comparison or verify it against the four structures first."""
    plan = _load("protocol", _PLAN)
    data = _load("mechanics", _INPUT)
    if structures is not None:
        from _remote_reporters import measure
        from replay_mbp_maltose import _check

        rebuilt = measure(plan, structures)
        try:
            _check(data, rebuilt, plan["model"]["tolerance"])
        except ValueError as error:
            raise ValueError("remote reporter coordinate check failed") from error
    return _report(plan, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New report path")
    parser.add_argument(
        "--structures", type=Path, help="Directory with the four pinned PDB files"
    )
    args = parser.parse_args()
    report = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, indent=2)
        stream.write("\n")
