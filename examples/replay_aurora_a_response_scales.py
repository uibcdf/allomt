"""Compare fixed TPX2 rate forecasts and revisit two published Aurora A fractions."""

import argparse
import json
from dataclasses import asdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from allomt import (
    FunctionalAssay,
    FunctionalReadout,
    ThermodynamicQuantity,
    assess_functional_modulation,
)

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PROTOCOL = _DATA / "aurora_a_scales_protocol.json"
_PIN = "e11dfe01ee5058e1b60afb7b6e38fbf20319ec57816874f36b9c1ce0addb3248"
_OBSERVATIONS = _DATA / "aurora_a_scales_observations.json"
_ORIGINAL_RATES = "9811cbf32cde9f6cef76e2d0e859e62236d7ae2ef4becf2dd2c8de83d552e9f7"
_ATP_PIN = "1ddead421688e725fbb4d3ab26a5fcb14c0c265ec10e806fb557795f6225952b"
_UNITS = {"ap": "1/s", "apparent": "1/min"}
_ONE = "dimensionless"


def _pinned(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"changed input: {path.name}")
    return json.loads(data)


def _read(record, unit, label):
    if record.get("unit") != unit or record.get("bounds") is None:
        raise ValueError(f"{label} requires bounds and unit {unit}")
    q = FunctionalReadout(record["value"], unit, label, record["bounds"])
    if q.bounds[0] <= 0 or (unit == _ONE and q.bounds[1] >= 1):
        raise ValueError(
            f"{label} lies outside the positive rate or open fraction domain"
        )
    return q


def _odds(p):
    return p / (1 - p)


def _odds_forecast(a, b, c):
    odds = _odds(c) * _odds(b) / _odds(a)
    return odds / (1 + odds)


def _numbers(q):
    # Keep the printed decimals exact for fold thresholds and strict ties.
    return tuple(Fraction(str(x)) for x in (q.value, *q.bounds))


def _relative_effect(before, after):
    x, low, high = _numbers(before)
    y, left, right = _numbers(after)
    if before.unit == _ONE:
        x, low, high, y, left, right = map(_odds, (x, low, high, y, left, right))
    return asdict(ThermodynamicQuantity(y / x, _ONE, (left / high, right / low)))


def _predict(a, b, c):
    """Both transfer rules decrease in A and increase in B and C."""
    av, al, ah = _numbers(a)
    bv, bl, bh = _numbers(b)
    cv, cl, ch = _numbers(c)
    rules = {"baseline": lambda x, y, z: z, "additive": lambda x, y, z: z + y - x}
    if a.unit == _ONE:
        rules["odds"] = _odds_forecast
    else:
        rules["multiplicative"] = lambda x, y, z: z * y / x
    predictions = {}
    for name, rule in rules.items():
        point = rule(av, bv, cv)
        low = rule(ah, bl, cl)
        high = rule(al, bh, ch)
        if low <= 0 or (a.unit == _ONE and high >= 1):
            raise ValueError(f"{name} forecast range outside this comparison's domain")
        predictions[name] = ThermodynamicQuantity(point, a.unit, (low, high))
    return predictions


def _error(prediction, observation):
    """A range spanning equality has minimum fold error one or absolute error zero."""
    p, lo, hi = _numbers(prediction)
    d, left, right = _numbers(observation)
    if prediction.unit == _ONE:
        point = abs(p - d)
        bounds = max(0, lo - right, left - hi), max(hi - left, right - lo)
    else:
        point = max(p / d, d / p)
        bounds = max(1, lo / right, left / hi), max(hi / left, right / lo)
    return point, asdict(ThermodynamicQuantity(point, _ONE, bounds))


def _qualifier(errors, limit):
    for name in ("additive", "multiplicative"):
        if errors[name] <= limit and all(
            errors[name] < value for other, value in errors.items() if other != name
        ):
            return name
    return None


def _score(controls, forecasts, d, endpoint, intervention, limit=None):
    a, b, c = controls
    contrast = assess_functional_modulation(
        FunctionalAssay(
            "Aurora A", endpoint, "TPX2", intervention, a.provenance, a.unit
        ),
        basal=a,
        probe_only=b,
        intervention_only=c,
        combined=d,
        neutral_margin=0,
    )
    row = {
        "assay": asdict(contrast.assay),
        "observation": asdict(d),
        "source_increment": asdict(contrast.probe_effect),
        "target_increment": asdict(contrast.probe_effect_with_intervention),
        "increment_difference": asdict(contrast.modulation),
        "odds_ratios" if a.unit == _ONE else "rate_ratios": {
            "source": _relative_effect(a, b),
            "target": _relative_effect(c, d),
        },
    }
    errors = {name: _error(pred, d) for name, pred in forecasts.items()}
    if limit is None:
        row["absolute_errors"] = {name: e[1] for name, e in errors.items()}
    else:
        row["fold_errors"] = {name: e[1] for name, e in errors.items()}
        row["qualifier"] = _qualifier(
            {name: e[0] for name, e in errors.items()}, Fraction(str(limit))
        )
    return row


def _known_fractions(protocol):
    """Read historical inputs through the hash chain in the two prior receipts."""
    refs = protocol["fractions"]
    pilot, transfer = (
        _pinned(_DATA / refs[k]["receipt"], refs[k]["sha256"]) for k in ("tmr", "ir")
    )
    initial = _pinned(
        _DATA / "aurora_a_population_execution.json",
        pilot["unphosphorylated_receipt_sha256"],
    )["population_shifts"]["active loop"]
    target = pilot["results"]["active loop"]
    yield (
        "tmr",
        pilot["source"]["doi"],
        [
            initial["reference_estimate"],
            initial["treated_estimate"],
            target["apo_only"]["prediction"],
            target["observation"],
        ],
    )

    case = _pinned(
        _DATA / "aurora_a_transfer_protocol.json", transfer["protocol_sha256"]
    )["comparisons"]["ir"]
    half = case["half_increment"]
    if half["unit"] != _ONE:
        raise ValueError("IR rounding requires a dimensionless increment")
    records = []
    for key in "abc":
        value = case[key]["value"]
        records.append(
            {**case[key], "bounds": (value - half["value"], value + half["value"])}
        )
    yield "ir", case["doi"], [*records, transfer["scores"]["ir"]["observation"]]


def _development(protocol):
    comparisons = {}
    for key, source, records in _known_fractions(protocol):
        controls = [_read(q, _ONE, source) for q in records[:3]]
        predictions = _predict(*controls)
        d = _read(records[3], _ONE, source)
        comparisons[key] = {
            "predictions": {name: asdict(p) for name, p in predictions.items()},
            **_score(
                controls,
                predictions,
                d,
                key,
                "phosphorylation" if key == "tmr" else "ADP",
            ),
        }
    return comparisons


def _atp_context(rate_ratios):
    """Decompose the apparent efficiency change only after scoring Table 1."""
    evidence = _pinned(_DATA / "aurora_a_atp_context.json", _ATP_PIN)
    km = {
        k: _read(evidence["atp_km"][k], "micromolar", f"ATP Km {k.upper()}")
        for k in "abcd"
    }
    for group, before, after in (("source", "a", "b"), ("target", "c", "d")):
        rate = rate_ratios[group]
        # (turnover_after / Km_after) / (turnover_before / Km_before)
        inverse_km = _relative_effect(km[after], km[before])
        bounds = tuple(
            r * k for r, k in zip(rate["bounds"], inverse_km["bounds"], strict=True)
        )
        evidence[f"{group}_pair"] = {
            "turnover_ratio": rate,
            "inverse_km_ratio": inverse_km,
            "apparent_efficiency_ratio": asdict(
                ThermodynamicQuantity(rate["value"] * inverse_km["value"], _ONE, bounds)
            ),
        }
    return evidence


def run(*, score=False, observations_path=_OBSERVATIONS):
    """Compute both rate forecasts first. Only --score reads outcome data."""
    protocol = _pinned(_PROTOCOL, _PIN)
    limit = protocol["limit"]
    if limit["unit"] != _ONE or limit["value"] < 1:
        raise ValueError("expected a dimensionless fold limit of at least one")
    controls, forecasts = {}, {}
    for key, unit in _UNITS.items():
        case = protocol["rates"][key]
        controls[key] = [_read(case[k], unit, case["doi"]) for k in "abc"]
        forecasts[key] = _predict(*controls[key])
        for name in ("additive", "multiplicative"):
            q = forecasts[key][name]
            if case[name] != {"value": q.value, "unit": q.unit}:
                raise ValueError(f"{key} differs from registered {name} forecast")
    report = {
        "issue": protocol["issue"],
        "design": protocol["design"],
        "score": protocol["score"],
        "protocol_sha256": _PIN,
        "limit": limit,
        "forecasts": {
            key: {name: asdict(q) for name, q in group.items()}
            for key, group in forecasts.items()
        },
    }
    if not score:
        return report

    content = observations_path.read_bytes()
    observations = json.loads(content)["rates"]
    report["observations_sha256"] = sha256(content).hexdigest()
    scores = {}
    for key, unit in _UNITS.items():
        record = observations.get(key)
        if record is None:
            scores[key] = None
            continue
        case = protocol["rates"][key]
        d = _read(record, unit, record["provenance"])
        scores[key] = _score(
            controls[key],
            forecasts[key],
            d,
            case["endpoint"],
            f"{case['source']} to {case['target']}",
            limit["value"],
        )
    report["rates"] = scores
    report["complete"] = None not in scores.values()
    report["common_qualifier"] = None
    if (
        report["complete"]
        and scores["ap"]["qualifier"] == scores["apparent"]["qualifier"]
    ):
        report["common_qualifier"] = scores["ap"]["qualifier"]
    report["retrospective_fractions"] = _development(protocol)
    if report["observations_sha256"] == _ORIGINAL_RATES:
        # Pair the published Km data only with the original turnover observations.
        report["post_hoc_atp"] = _atp_context(scores["apparent"]["rate_ratios"])
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--score", action="store_true", help="Read outcomes and prior fractions"
    )
    args = parser.parse_args()
    result = run(score=args.score)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
