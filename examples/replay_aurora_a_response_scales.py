"""Compare fixed TPX2 rate forecasts and revisit two published Aurora A fractions."""

import argparse
import json
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path

from allomt import (
    FunctionalAssay,
    FunctionalReadout,
    ProbeResponse,
    ThermodynamicQuantity,
    compare_response_scales,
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


def _rate_pairs(case, unit):
    a, b, c = [_read(case[k], unit, case["doi"]) for k in "abc"]
    assay = FunctionalAssay(
        "Aurora A",
        case["endpoint"],
        "TPX2",
        f"{case['source']} to {case['target']}",
        case["doi"],
        unit,
    )
    return (
        ProbeResponse(assay, case["source"], case["credit"], "positive", a, b),
        ProbeResponse(assay, case["target"], case["credit"], "positive", c, None),
    )


def _predictions(comparison):
    return {name: asdict(row.prediction) for name, row in comparison.results.items()}


def _qualifier(errors, limit):
    for name in ("additive", "multiplicative"):
        if errors[name] <= limit and all(
            errors[name] < value for other, value in errors.items() if other != name
        ):
            return name
    return None


def _score(comparison):
    # Preserve the registered point-error rule and the original report shape.
    contrast = comparison.contrast
    rates = comparison.error_metric == "fold"
    relative = comparison.results["multiplicative" if rates else "odds"]
    errors = {name: asdict(result.error) for name, result in comparison.results.items()}
    row = {
        "assay": asdict(contrast.assay),
        "observation": asdict(contrast.combined),
        "source_increment": asdict(contrast.probe_effect),
        "target_increment": asdict(contrast.probe_effect_with_intervention),
        "increment_difference": asdict(contrast.modulation),
        "rate_ratios" if rates else "odds_ratios": {
            "source": asdict(relative.source_effect),
            "target": asdict(relative.target_effect),
        },
        "fold_errors" if rates else "absolute_errors": errors,
    }
    if rates:
        row["qualifier"] = _qualifier(
            {name: error["value"] for name, error in errors.items()},
            comparison.tolerance.value,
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
        a, b, c, d = [_read(q, _ONE, source) for q in records]
        first, second = (
            ("unphosphorylated", "phosphorylated")
            if key == "tmr"
            else ("no nucleotide", "ADP")
        )
        assay = FunctionalAssay(
            "Aurora A",
            key,
            "TPX2",
            "phosphorylation" if key == "tmr" else "ADP",
            source,
            _ONE,
        )
        comparison = compare_response_scales(
            ProbeResponse(assay, first, source, "fraction", a, b),
            ProbeResponse(assay, second, source, "fraction", c, d),
            tolerance=ThermodynamicQuantity(0, _ONE),
        )
        comparisons[key] = {
            "predictions": _predictions(comparison),
            **_score(comparison),
        }
    return comparisons


def _atp_context(rate_ratios):
    """Decompose the apparent efficiency change only after scoring Table 1."""
    evidence = _pinned(_DATA / "aurora_a_atp_context.json", _ATP_PIN)
    km = {
        k: _read(evidence["atp_km"][k], "micromolar", f"ATP Km {k.upper()}")
        for k in "abcd"
    }
    assay = FunctionalAssay(
        "Aurora A",
        "ATP Km",
        "TPX2",
        "T287A/T288A to T287A",
        evidence["source"],
        "micromolar",
    )
    for group, preparation, before, after in (
        ("source", "T287A/T288A", "a", "b"),
        ("target", "T287A", "c", "d"),
    ):
        rate = rate_ratios[group]
        # (turnover_after / Km_after) / (turnover_before / Km_before)
        pair = ProbeResponse(
            assay, preparation, evidence["location"], "positive", km[before], km[after]
        )
        inverse_km = asdict(pair.factor(inverse=True))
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
    tolerance = ThermodynamicQuantity(**limit)
    pairs, forecasts = {}, {}
    for key, unit in _UNITS.items():
        case = protocol["rates"][key]
        pairs[key] = _rate_pairs(case, unit)
        comparison = compare_response_scales(
            *pairs[key], tolerance=tolerance, error_metric="fold"
        )
        forecasts[key] = _predictions(comparison)
        for name in ("additive", "multiplicative"):
            q = comparison.results[name].prediction
            if case[name] != {"value": q.value, "unit": q.unit}:
                raise ValueError(f"{key} differs from registered {name} forecast")
    report = {
        "issue": protocol["issue"],
        "design": protocol["design"],
        "score": protocol["score"],
        "protocol_sha256": _PIN,
        "limit": limit,
        "forecasts": forecasts,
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
        d = _read(record, unit, record["provenance"])
        source, target = pairs[key]
        scores[key] = _score(
            compare_response_scales(
                source,
                replace(target, with_probe=d),
                tolerance=tolerance,
                error_metric="fold",
            )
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
