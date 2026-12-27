"""Replay the exploratory MBP probe orientation and steric-access comparison."""

import argparse
import json
from math import hypot, isfinite, sqrt
from pathlib import Path

from score_mbp_probe import _pinned, _score

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PROTOCOL = "d909a9ec0185e4a9590e9676e2efd602f66c2283bc4fede5b0ac860b82d0aec5"
_MOMENTS = "9524e7de1c40aa503180c7c78d0784a9045799879d510cd6236cc3d2610f59f5"


def _means(horizontal):
    """Convert centre columns into mean distances using ticks 40 and 45."""
    x = horizontal["tick_x"]
    if len(x) != 8 or not all(map(isfinite, x)) or x[5] <= x[0]:
        raise ValueError("invalid horizontal scale")
    pixels = (x[5] - x[0]) / 5
    if any(abs(tick - x[0] - i * pixels) > 1 for i, tick in enumerate(x)):
        raise ValueError("inconsistent distance calibration")
    free, bound = horizontal["mean_x"]
    if not all(x[0] <= col <= x[-1] for col in (free, bound)):
        raise ValueError("invalid mean position")
    shift = (bound - free) / pixels
    error = max(0.10, 4 / pixels)
    return {
        "means": [40 + (col - x[0]) / pixels for col in (free, bound)],
        "shift": shift,
        "shift_sensitivity": [shift - 2 * error, shift + 2 * error],
    }


def _envelope(probe, backbone, interval, factor):
    """Independent terms mix by their fractions of the free variance."""
    low, high = interval
    if not (
        0 < low <= high
        and factor >= 1
        and min(probe, backbone) > 0
        and all(map(isfinite, (low, high, factor, probe, backbone)))
    ):
        raise ValueError("invalid variance mixture")
    left, right = sorted((probe, backbone))
    return {
        "probe_ratio": probe,
        "backbone_ratio": backbone,
        "half_ratio": hypot(probe, backbone) / sqrt(2),
        "range": [left, right],
        "intersects_readings": left <= high and right >= low,
        "within_factor_somewhere": left <= high * factor and right >= low / factor,
    }


def _validate(data, plan):
    if (
        data["length_unit"] != plan["length_unit"]
        or plan["length_unit"] != "angstrom"
        or data["variance_unit"] != "angstrom**2"
        or plan["angle_unit"] != "degree"
        or data["pair"] != plan["pair"]
        or plan["pair"] != [322, 278]
    ):
        raise ValueError("incorrect MBP positions or units")
    if data["settings"].keys() != plan["settings"].keys():
        raise ValueError("missing orientation experiment")
    for key in ("cb_separation", "cb_to_sugar", "screening_radii"):
        if len(data[key]) != 2 or not all(isfinite(v) and v > 0 for v in data[key]):
            raise ValueError("invalid MBP screening distance")
    radii = data["screening_radii"]
    if min(data["cb_separation"]) <= sum(radii):
        raise ValueError("probe volumes could overlap")
    for name, rows in data["settings"].items():
        model = plan["model"] | plan["settings"][name]
        bins = model["bins"]
        if set(rows) != {"A", "B", "C", "common_A", "common_C"}:
            raise ValueError("missing state or control")
        for row in rows.values():
            if len(row["counts"]) != 2 or any(
                type(n) is not int for n in row["counts"]
            ):
                raise ValueError("require two orientation counts")
            mean, sd = row["mean"], row["sd"]
            v1, v2 = row["conditional_mean_variances"]
            if not (
                mean > 0
                and sd > 0
                and isfinite(mean + sd + v1 + v2)
                and min(v1, v2) >= 0
                and v1 + v2 <= sd**2 + 1e-6
            ):
                raise ValueError("invalid product distribution moments")
        for i, (a, b, c, ac, cc) in enumerate(
            zip(
                *(rows[k]["counts"] for k in ("A", "B", "C", "common_A", "common_C")),
                strict=True,
            )
        ):
            limit = max(
                model["first_clearance"],
                model["mid_clearance"],
                model["center_clearance"][i],
            )
            if model["first_length"][i] + model["reach"][i] + limit > radii[i]:
                raise ValueError("insufficient screening radius")
            if data["cb_to_sugar"][i] > radii[i] and b != c:
                raise ValueError("occlusion outside sugar reach")
            if not (
                0 < ac == cc <= min(a, c)
                and c <= b <= bins**2
                and a <= bins**2
                and ac >= a + c - bins**2
            ):
                raise ValueError("invalid orientation overlap")
        if rows["B"]["counts"] == rows["C"]["counts"] and rows["B"] != rows["C"]:
            raise ValueError("same bound orientations gave different results")


def _contrast(free, bound, smoothing):
    a, c = free["sd"], bound["sd"]
    return {
        "mean_shift": bound["mean"] - free["mean"],
        "width_ratio": c / a,
        "smoothed_ratio": hypot(c, smoothing) / hypot(a, smoothing),
        "variance_change": c**2 - a**2,
        "conditional_variance_changes": [
            y - x
            for x, y in zip(
                free["conditional_mean_variances"],
                bound["conditional_mean_variances"],
                strict=True,
            )
        ],
    }


def _compare(plan, data, forecast, readings):
    _validate(data, plan)
    previous = _score(forecast, readings)
    if (
        forecast["pair"] != data["pair"]
        or forecast["protocol_sha256"] != plan["prior"]["protocol_sha256"]
        or previous["passes"] is None
    ):
        raise ValueError("ineligible previous comparison")
    observations = {
        key: item["observation"] | _means(plan["x_pixels"][key])
        for key, item in previous["results"].items()
    }
    factor = previous["criteria"]["max_error_factor"]
    settings = {}
    for name, rows in data["settings"].items():
        free, bound = rows["A"], rows["C"]
        primary = _contrast(free, bound, plan["smoothing_sd"])
        checks = []
        for prior in forecast["forecasts"]:
            nominal = prior["nominal"]
            if nominal["fraction"] != 1 or nominal["weight"] != 1:
                raise ValueError("require the unscaled mechanical prediction")
            for state, backbone in (
                ("B", nominal["baselines"]["B"]),
                ("I", nominal["baselines"]["I"]),
                ("C", nominal["width_ratio"]),
            ):
                # Reinforcing the receptor changes its modes but leaves B's
                # probe geometry and its sugar-free environment unchanged.
                ratio = rows["B" if state == "I" else state]["sd"] / free["sd"]
                for key, observed in observations.items():
                    check = _envelope(ratio, backbone, observed["sensitivity"], factor)
                    checks.append(
                        {
                            "cutoff": prior["cutoff"],
                            "state": state,
                            "chelate": key,
                            **check,
                        }
                    )
        settings[name] = {
            "free": free,
            "bound": bound,
            "state_specific": primary,
            "common": _contrast(
                rows["common_A"], rows["common_C"], plan["smoothing_sd"]
            ),
            "common_counts": rows["common_A"]["counts"],
            "sugar_exclusions": [
                b - c for b, c in zip(rows["B"]["counts"], bound["counts"], strict=True)
            ],
            "mixtures": checks,
        }
    return {
        "protocol_sha256": _PROTOCOL,
        "moments_sha256": _MOMENTS,
        "prior": plan["prior"],
        "pair": plan["pair"],
        "length_unit": data["length_unit"],
        "variance_unit": data["variance_unit"],
        "smoothing_sd": plan["smoothing_sd"],
        "error_factor": factor,
        "maltose_mM": previous["maltose_mM"],
        "observations": observations,
        "settings": settings,
        "independent_validation": False,
    }


def run(*, structures=None, paper=None):
    """Replay pinned moments or first verify them and the source plot coordinates."""
    plan = _pinned(_DATA / "mbp_labels_protocol.json", _PROTOCOL)
    data = _pinned(_DATA / "mbp_labels_moments.json", _MOMENTS)
    prior = plan["prior"]
    forecast = _pinned(_DATA / "mbp_probe_forecast.json", prior["forecast_sha256"])
    readings = _pinned(_DATA / "mbp_probe_readings.json", prior["readings_sha256"])
    if paper is not None:
        from _mbp_probe_panels import verify

        verify(paper, readings, horizontal=plan["x_pixels"])
    if structures is not None:
        from _mbp_labels import measure
        from replay_mbp_maltose import _check

        old = _pinned(_DATA / "mbp_probe_protocol.json", prior["protocol_sha256"])
        _check(data, measure(plan, old, structures), 1e-8)
    return _compare(plan, data, forecast, readings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures", type=Path, help="Verify on 1OMP.pdb and 1ANF.pdb"
    )
    parser.add_argument(
        "--paper", type=Path, help="Verify panels 2C and 4D in the pinned PDF"
    )
    args = parser.parse_args()
    result = run(structures=args.structures, paper=args.paper)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write("\n")
