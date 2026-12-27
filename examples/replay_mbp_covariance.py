"""Check MBP probe chemistry and bound the correlations required by both widths."""

import argparse
import json
from itertools import pairwise
from math import ceil, copysign, fsum, isclose, isfinite, sqrt
from pathlib import Path

import replay_mbp_labels as labels
from score_mbp_probe import _pinned

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PLAN = "20dbaaba0d6e7a35c1ebb5dc3cb01e95f44dbfccd8672bf4789b57cc4e6f3ac8"
_READINGS = "5f33b9881e56218de9123cf630355f408b064079305e4288a7326c4951c37199"
_STRESSES = {
    "nominal": (0, 0),
    "higher": (2, 0),
    "lower": (-2, 0),
    "wider": (0, 1),
    "narrower": (0, -1),
}


def _step(ticks, count, limits):
    if len(ticks) != count or not all(map(isfinite, ticks)) or ticks[-1] <= ticks[0]:
        raise ValueError("invalid axis")
    spacing = (ticks[-1] - ticks[0]) / (count - 1)
    if any(abs(t - ticks[0] - i * spacing) > 1.5 for i, t in enumerate(ticks)):
        raise ValueError("inconsistent tick positions")
    return (limits[1] - limits[0]) / (ticks[-1] - ticks[0])


def _transfer(r, r0):
    return 1 / (1 + (r / r0) ** 6)


def _ambiguity(efficiency, r0, offset):
    """Construct two distributions with the same efficiency and unequal widths."""
    if not 0 < efficiency < 1:
        raise ValueError("efficiency outside open unit interval")
    single = r0 * (1 / efficiency - 1) ** (1 / 6)
    if not 0 < offset < single:
        raise ValueError("invalid illustrative distance offset")
    near, far = single - offset, single + offset
    e0, e1 = _transfer(near, r0), _transfer(far, r0)
    weight = (efficiency - e1) / (e0 - e1)
    return {
        "single_distance": single,
        "two_distances": [near, far],
        "near_probability": weight,
        "two_point_sd": (far - near) * sqrt(weight * (1 - weight)),
    }


def _efficiencies(panel, plan):
    scale = plan["efficiency"]
    dx = _step(panel["x"], 6, scale["x_axis"])
    dy = _step(panel["y"], 6, scale["y_axis"])
    result = {}
    for key, metal in plan["paper"]["chemistries"].items():
        values = []
        for x, y in panel[key]:
            prediction = (x - panel["x"][0]) * dx
            observed = (panel["y"][-1] - y) * dy
            if not 0 < observed < 1:
                raise ValueError("invalid observed efficiency")
            values.append(
                {
                    "predicted": prediction,
                    "observed": observed,
                    "examples": _ambiguity(
                        prediction, metal["R0"], scale["alternative_offset"]
                    ),
                }
            )
        if len(values) != 2 or values[0]["observed"] <= values[1]["observed"]:
            raise ValueError("ambiguous state order")
        result[key] = {
            "label": metal["label"],
            "R0": metal["R0"],
            "density_panel": metal["density"],
            "states": values,
        }
    return result


def _integrate(knots, r0):
    """Integrate a piecewise-linear density with Simpson panels of at most 0.2 Å."""
    samples = []
    for (x0, y0), (x1, y1) in pairwise(knots):
        if not (0 < x0 < x1 and min(y0, y1) >= 0 and isfinite(x1 + y0 + y1)):
            raise ValueError("invalid density trace")
        n = ceil((x1 - x0) / 0.2)
        step = (x1 - x0) / n
        for i in range(n):
            for j, weight in ((0, 1), (0.5, 4), (1, 1)):
                x = x0 + (i + j) * step
                y = y0 + (y1 - y0) * (i + j) / n
                samples.append((x, y * step * weight / 6))
    area = fsum(w for _, w in samples)
    if not 0.95 <= area <= 1.05:
        raise ValueError("check density area before normalisation")
    center = fsum(x * w for x, w in samples) / area
    variance = fsum((x - center) ** 2 * w for x, w in samples) / area
    return {
        "area": area,
        "mean": center,
        "sd": sqrt(variance),
        "efficiency": fsum(_transfer(x, r0) * w for x, w in samples) / area,
    }


def _ruthenium(panel, plan, ru, stress):
    spec = plan["density"]
    dx = _step(panel["x"], 8, spec["x_axis"])
    dy = _step(panel["y"], 8, spec["y_axis"])
    lift, stretch = _STRESSES[stress]
    result = []
    for trace, (left, right), marker in zip(
        panel["Ru"], spec["tails"], ru["states"], strict=True
    ):
        if len(trace) < 3 or not all(isfinite(x + y) for x, y in trace):
            raise ValueError("missing density trace")
        peak = min(trace, key=lambda point: point[1])[0]
        knots = [(left, 0)]
        for x, y in trace:
            if x != peak:
                x += stretch * copysign(1, x - peak)
            knots.append(
                ((x - panel["x"][0]) * dx, max(0, panel["y"][-1] - y + lift) * dy)
            )
        knots.append((right, 0))
        row = _integrate(knots, ru["R0"])
        error = row["efficiency"] - marker["predicted"]
        if abs(error) > plan["efficiency"]["max_difference"]:
            raise ValueError("integrated Ru efficiency disagrees with Figure 8A")
        # Remove only the stated Gaussian kernel variance, never a linear width.
        variance = row["sd"] ** 2 - spec["smoothing_sd"] ** 2
        if variance <= 0:
            raise ValueError("kernel exhausts probe variance")
        result.append(
            row | {"efficiency_residual": error, "unsmoothed_sd": sqrt(variance)}
        )
    return result


def _allowed_scale(probe, interval, cap):
    """Return the possible backbone SDs when |rho| <= cap in one state."""
    low, high = interval
    # The upper observed width must reach the most destructive covariance.
    # The lower one must stay below the most constructive covariance.
    base = probe**2 * (1 - cap**2)
    if high**2 < base:
        return None
    radius = sqrt(high**2 - base)
    shift = cap * probe
    start = max(0, shift - radius, sqrt(max(0, low**2 - base)) - shift)
    return start, shift + radius


def _bound(probes, backbone, widths, error):
    """Minimise max(|rho_free|, |rho_bound|) over all admissible scales."""
    if (
        len(probes) != 2
        or len(widths) != 2
        or min(probes) <= 0
        or backbone <= 0
        or not 0 <= error < min(widths)
        or not all(map(isfinite, (*probes, backbone, *widths, error)))
    ):
        raise ValueError("invalid scale or width")
    # Divide every length in the bound state by the mechanical ratio. The
    # unknown backbone SD is now t in both equations, including the cross term.
    p, q = probes[0], probes[1] / backbone
    a, b = widths
    free = (a - error, a + error)
    bound = ((b - error) / backbone, (b + error) / backbone)

    # One rho is possible precisely when the two observed radii can
    # complete a triangle with the distance between the two probe lengths.
    side = abs(p - q)
    gap = max(
        0,
        free[0] - bound[1] - side,
        bound[0] - free[1] - side,
        side - free[1] - bound[1],
    )
    result = {"common_possible": gap <= 1e-12, "triangle_gap": gap}

    def scales(cap):
        first = _allowed_scale(p, free, cap)
        second = _allowed_scale(q, bound, cap)
        if first is None or second is None:
            return None
        start = max(first[0], second[0])
        end = min(first[1], second[1])
        if start <= end:
            return start, end
        # Retain exact tangencies up to floating point round-off at the two
        # analytic endpoints. The interior search must stay on the feasible side.
        if cap in (0, 1) and isclose(start, end, rel_tol=1e-14):
            return start, start
        return None

    if scales(1) is None:
        return result | {"min_max_abs_rho": None, "witness": None}
    low, high = 0.0, 1.0
    if scales(0) is not None:
        high = 0.0
    else:
        for _ in range(60):
            mid = (low + high) / 2
            if scales(mid) is None:
                low = mid
            else:
                high = mid
    start, end = scales(high)
    t = (start + end) / 2

    def rho(probe, limits):
        if t == 0:
            return None
        uncoupled = probe**2 + t**2
        target = min(limits[1] ** 2, max(limits[0] ** 2, uncoupled))
        value = (target - uncoupled) / (2 * probe * t)
        if abs(value) > high + 1e-9:
            raise ValueError("inconsistent correlation witness")
        return min(1.0, max(-1.0, value))

    return result | {
        "min_max_abs_rho": high,
        "witness": {"free_backbone_sd": t, "rho": [rho(p, free), rho(q, bound)]},
    }


def _comparisons(probes, observation, forecasts):
    results = []
    widths = observation["widths_angstrom"]
    for row in forecasts:
        model = row["nominal"]
        if row["direct"] or model["fraction"] != 1 or model["weight"] != 1:
            raise ValueError("ineligible backbone forecast")
        for name, ratio in (
            ("B", model["baselines"]["B"]),
            ("I", model["baselines"]["I"]),
            ("C", model["width_ratio"]),
        ):
            results.append(
                {
                    "model": name,
                    "cutoff": row["cutoff"],
                    "backbone_ratio": ratio,
                    "point": _bound(probes, ratio, widths, 0),
                    "interval": _bound(
                        probes, ratio, widths, observation["reading_error_angstrom"]
                    ),
                }
            )
    return {"probe_sd": probes, "comparisons": results}


def _study(plan, readings, prior, forecast):
    if (
        readings["pdf_sha256"] != plan["paper"]["sha256"]
        or plan["pair"] != prior["pair"]
        or prior["pair"] != forecast["pair"]
        or plan["length_unit"] != prior["length_unit"]
        or prior["length_unit"] != "angstrom"
        or plan["states"] != ["resting", "active"]
        or prior["maltose_mM"] != [0, 3]
    ):
        raise ValueError("incompatible MBP study")
    observations = prior["observations"]
    efficiencies = _efficiencies(readings["8A"], plan)
    comparisons = forecast["forecasts"]
    curves = {}
    for name in _STRESSES:
        states = _ruthenium(readings["1C"], plan, efficiencies["Ru"], name)
        curves[name] = {
            "states": states,
            "as_plotted": _comparisons(
                [s["sd"] for s in states], observations["Ru"], comparisons
            ),
            "without_kernel": _comparisons(
                [s["unsmoothed_sd"] for s in states], observations["Ru"], comparisons
            ),
        }
    shared = {}
    for name, setting in prior["settings"].items():
        sd = [setting["free"]["sd"], setting["bound"]["sd"]]
        shared[name] = {
            key: _comparisons(sd, o, comparisons) for key, o in observations.items()
        }
    return {
        "protocol_sha256": _PLAN,
        "readings_sha256": _READINGS,
        "prior": plan["prior"],
        "pair": plan["pair"],
        "length_unit": "angstrom",
        "states": plan["states"],
        "observations": observations,
        "efficiencies": efficiencies,
        "chemistry_specific": {"Ru": curves, "Fe": None},
        "shared_geometry": shared,
        "independent_validation": False,
    }


def run(*, paper=None, measurements=None):
    """Replay the existing measurements and optionally check the original PDF panels."""
    plan = _pinned(_DATA / "mbp_covariance_protocol.json", _PLAN)
    readings = _pinned(_DATA / "mbp_covariance_readings.json", _READINGS)
    if paper is not None:
        from _mbp_covariance_panels import read

        if read(paper, plan) != readings:
            raise ValueError("changed Gordon plot readings")
    prior = labels.run(paper=measurements)
    pins = plan["prior"]
    if (
        pins["moments_sha256"] != prior["moments_sha256"]
        or pins["plan_sha256"] != prior["protocol_sha256"]
        or pins["readings_sha256"] != prior["prior"]["readings_sha256"]
        or pins["forecast_sha256"] != prior["prior"]["forecast_sha256"]
    ):
        raise ValueError("changed source study")
    forecast = _pinned(_DATA / "mbp_probe_forecast.json", pins["forecast_sha256"])
    return _study(plan, readings, prior, forecast)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--paper", type=Path, help="Verify the two Gordon et al. panels"
    )
    parser.add_argument(
        "--measurements", type=Path, help="Verify the two Zagotta et al. panels"
    )
    args = parser.parse_args()
    result = run(paper=args.paper, measurements=args.measurements)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write("\n")
