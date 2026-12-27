"""Score the committed MBP forecast using the plotted widths from panels 2C and 4D."""

import argparse
import json
from hashlib import sha256
from math import isfinite, log
from pathlib import Path

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_FORECAST = "8f779fd321d7f6b5717bff765866e6dddfd481f51e71f23f31bddef8d115857e"
_READINGS = "ae6de1ac57abd5ba43ee8d0ad5efb7e4be4eeaac8b4ac366b4c42b7ae504f24d"


def _pinned(path, expected):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"unexpected {path.name}")
    return json.loads(raw)


def _observation(panel, tick_labels):
    """Read mean fitted widths from the two black crosses in one panel."""
    ticks = panel["tick_y"]
    if not (
        len(ticks) == len(tick_labels) == 6
        and tick_labels == [10, 8, 6, 4, 2, 0]
        and all(isfinite(y) and 0 <= y < panel["pixels"][1] for y in ticks)
        and ticks[-1] > ticks[0]
    ):
        raise ValueError("invalid vertical scale")
    step = 10 / (ticks[-1] - ticks[0])
    if any(
        abs((ticks[-1] - y) - label / step) > 1
        for y, label in zip(ticks, tick_labels, strict=True)
    ):
        raise ValueError("inconsistent tick calibration")
    if panel["mean_y"] is None:
        return None
    free, bound = panel["mean_y"]
    free, bound = ((ticks[-1] - y) * step for y in (free, bound))
    error = max(0.1, 4 * step)
    if not (error < free <= 10 and error < bound <= 10):
        raise ValueError("invalid plotted width")
    return {
        "panel": panel["panel"],
        "n": panel["n"],
        "widths_angstrom": [free, bound],
        "reading_error_angstrom": error,
        "ratio": bound / free,
        "sensitivity": [
            (bound - error) / (free + error),
            (bound + error) / (free - error),
        ],
    }


def _evaluate(prediction, targets, criteria):
    """Bound errors and baseline gains over a log-ratio interval."""
    p = log(prediction["width_ratio"])
    refs = {k: log(v) for k, v in prediction["baselines"].items()}
    points = [log(y) for y in targets]
    # Absolute error is convex. The difference of two absolute errors
    # is monotone between their centres and constant beyond them.
    worst = max(abs(y - p) for y in points)
    gains = {k: min(abs(y - b) - abs(y - p) for y in points) for k, b in refs.items()}
    if min(gains.values()) > prediction["max_log_gain"] + 1e-12:
        raise ValueError("gain exceeds the committed bound")
    accurate = worst <= log(criteria["max_error_factor"])
    improves = min(gains.values()) >= log(criteria["min_gain_factor"])
    return {
        "max_absolute_log_error": worst,
        "minimum_log_gains": gains,
        "within_limit": accurate,
        "beats_baselines": improves,
        "passes": accurate and improves and prediction["above_median"],
    }


def _comparison(row, observation, criteria):
    def score(prediction):
        estimates = {
            k: abs(log(ratio / observation["ratio"]))
            for k, ratio in prediction["baselines"].items()
        }
        return {
            "weight": prediction["weight"],
            "fraction": prediction["fraction"],
            "width_ratio": prediction["width_ratio"],
            "baseline_errors": estimates,
            "point": _evaluate(prediction, [observation["ratio"]], criteria),
            "interval": _evaluate(prediction, observation["sensitivity"], criteria),
        }

    if observation is None or row["direct"]:
        return {"cutoff": row["cutoff"], "direct": row["direct"], "passes": None}
    nominal = score(row["nominal"])
    return {
        "cutoff": row["cutoff"],
        "nominal": nominal,
        "sensitivities": [score(v) for v in row["sensitivities"]],
        "passes": nominal["interval"]["passes"],
    }


def _score(forecast, readings):
    if (
        readings["forecast_sha256"] != _FORECAST
        or readings["unit"] != "angstrom"
        or readings["pair"] != forecast["pair"]
        or readings["maltose_mM"] != forecast["conditions_mM"]
    ):
        raise ValueError("incompatible endpoint or conditions")
    if set(readings["panels"]) != set(forecast["samples"]):
        raise ValueError("missing probe chemistry")
    rows = forecast["forecasts"]
    if [row["cutoff"] for row in rows] != [12, 14] or any(
        row["contact_control_direct"] != [211] for row in rows
    ):
        raise ValueError("incomplete model or direct-contact check")
    results = {}
    for name, spec in forecast["samples"].items():
        panel = readings["panels"][name]
        if panel["panel"] != spec["panel"] or panel["n"] != spec["n"]:
            raise ValueError("changed measurement series")
        observation = _observation(panel, readings["ticks_angstrom"])
        results[name] = {
            "label": spec["label"],
            "observation": observation,
            "comparisons": [
                _comparison(row, observation, forecast["decision"]) for row in rows
            ],
        }
    flags = [row["passes"] for item in results.values() for row in item["comparisons"]]
    return {
        "forecast_sha256": _FORECAST,
        "readings_sha256": _READINGS,
        "source": readings["source"],
        "maltose_mM": readings["maltose_mM"],
        "pair": forecast["pair"],
        "uncertainty": readings["uncertainty"],
        "criteria": forecast["decision"],
        "results": results,
        "passes": None if None in flags else all(flags),
        "experimental_confidence": None,
        "new_protein_tested": False,
    }


def run(*, forecast=None, paper=None):
    """Compare only the prespecified forecast. Optionally remeasure the original PDF."""
    frozen = _pinned(forecast or _DATA / "mbp_probe_forecast.json", _FORECAST)
    readings = _pinned(_DATA / "mbp_probe_readings.json", _READINGS)
    if paper is not None:
        from _mbp_probe_panels import verify

        verify(paper, readings)
    return _score(frozen, readings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New score report path")
    parser.add_argument(
        "--forecast",
        type=Path,
        help="Verify a regenerated forecast against the commitment",
    )
    parser.add_argument(
        "--paper", type=Path, help="Verify the plotted means in the source PDF"
    )
    args = parser.parse_args()
    result = run(forecast=args.forecast, paper=args.paper)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write("\n")
