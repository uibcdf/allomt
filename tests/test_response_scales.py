import json
from dataclasses import asdict, replace
from itertools import product
from math import exp, log, nextafter

import pytest

from allomt import (
    FunctionalAssay,
    FunctionalReadout,
    ProbeResponse,
    ResponseScaleComparison,
    ResponseScaleResult,
    ThermodynamicQuantity,
    compare_response_scales,
)

_ONE = "dimensionless"
_ASSAY = FunctionalAssay(
    "model receptor",
    "response",
    "probe at level 1",
    "preparation change",
    "same buffer",
    "1/s",
    "site A",
)


def _pair(a, b, *, label="source", kind="positive", unit="1/s", width=0):
    def readout(value, state):
        if value is None:
            return None
        bounds = None if width is None else (value - width, value + width)
        return FunctionalReadout(value, unit, f"{label} {state}", bounds)

    return ProbeResponse(
        replace(_ASSAY, unit=unit),
        label,
        "calibration A",
        kind,
        readout(a, "unexposed"),
        readout(b, "exposed"),
    )


def _compare(source, target, limit=1.5):
    return compare_response_scales(
        source,
        target,
        tolerance=ThermodynamicQuantity(limit, _ONE),
        error_metric="fold",
    )


def test_effects_compare_compatible_assays_but_distinguish_scales():
    source = _pair(2, 4)
    target = _pair(6, 12, label="target", width=0.25)
    report = _compare(source, target, 1.1)
    assert isinstance(report, ResponseScaleComparison)
    assert report.match.status == "compatible"
    assert report.source == source and report.target == target
    assert report.contrast.modulation.value == 4
    additive = report.results["additive"]
    assert isinstance(additive, ResponseScaleResult)
    assert additive.source_effect.value == 2
    assert additive.target_effect.value == 6
    assert additive.prediction == ThermodynamicQuantity(8, "1/s", (7.75, 8.25))
    assert additive.status == "outside_tolerance"
    assert report.results["baseline"].status == "outside_tolerance"
    relative = report.results["multiplicative"]
    assert relative.source_effect == ThermodynamicQuantity(2, _ONE, (2, 2))
    assert relative.target_effect.bounds == pytest.approx((11.75 / 6.25, 12.25 / 5.75))
    assert relative.prediction == ThermodynamicQuantity(12, "1/s", (11.5, 12.5))
    assert relative.error.value == 1
    assert relative.error.unit == _ONE
    assert relative.error.bounds == pytest.approx((1, 12.25 / 11.5))
    assert relative.status == "within_tolerance"
    saved = json.loads(json.dumps(asdict(report), allow_nan=False))
    assert saved["target"]["with_probe"]["provenance"] == "target exposed"
    assert saved["tolerance"] == {"value": 1.1, "unit": _ONE, "bounds": None}


def test_signed_endpoint_and_overlapping_error_intervals():
    source = _pair(-3, 1, kind="additive", width=0.25)
    target = _pair(-4, 0, kind="additive", width=0.5)
    report = compare_response_scales(
        source, target, tolerance=ThermodynamicQuantity(1, "1/s")
    )
    assert set(report.results) == {"baseline", "additive"}
    assert source.factor() is None
    row = report.results["additive"]
    assert row.prediction.value == 0
    assert row.error == ThermodynamicQuantity(0, "1/s", (0, 1.5))
    assert row.status == "unresolved"


def test_rescaling_a_rate_preserves_the_fold_decision():
    seconds = _compare(_pair(2, 4), _pair(6, 12, width=0.25), 1.1)
    minutes = _compare(
        _pair(120, 240, unit="1/min"), _pair(360, 720, width=15, unit="1/min"), 1.1
    )
    for key, original in seconds.results.items():
        converted = minutes.results[key]
        assert converted.prediction.unit == "1/min"
        assert converted.prediction.value == original.prediction.value * 60
        assert converted.status == original.status
        assert converted.error == original.error


def test_observed_fraction_at_boundary_does_not_move_the_forecast():
    source = _pair(0.1, 0.25, kind="fraction", unit=_ONE)
    control = _pair(0.5, None, kind="fraction", unit=_ONE)
    target = _pair(0.5, 1, kind="fraction", unit=_ONE)
    tolerance = ThermodynamicQuantity(0.25, _ONE)
    masked = compare_response_scales(source, control, tolerance=tolerance)
    observed = compare_response_scales(source, target, tolerance=tolerance)
    odds = observed.results["odds"]
    assert odds.prediction == masked.results["odds"].prediction
    assert odds.target_effect is None
    assert odds.error.value == 0.25 and odds.status == "within_tolerance"


def test_fraction_transfer_matches_logit_and_does_not_follow_unit_alone():
    source = _pair(0.1, 0.25, kind="fraction", unit=_ONE, width=0.01)
    target = _pair(0.5, 0.75, kind="fraction", unit=_ONE, width=0.01)
    tol = ThermodynamicQuantity(0.05, _ONE)
    result = compare_response_scales(source, target, tolerance=tol)
    row = result.results["odds"]

    def logit(p):
        return log(p / (1 - p))

    corners = product(
        *(
            q.bounds
            for q in (source.without_probe, source.with_probe, target.without_probe)
        )
    )
    predictions = [1 / (1 + exp(logit(a) - logit(b) - logit(c))) for a, b, c in corners]
    assert row.prediction.bounds == pytest.approx((min(predictions), max(predictions)))
    assert row.prediction.value == 0.75
    assert row.source_effect.value == row.target_effect.value == 3
    assert row.error.bounds[0] == 0
    assert result.results["additive"].prediction.value == 0.65
    assert result.results["additive"].status == "outside_tolerance"
    positive = compare_response_scales(
        replace(source, kind="positive"),
        replace(target, kind="positive"),
        tolerance=tol,
    )
    assert "odds" not in positive.results
    assert positive.results["multiplicative"].prediction.value == 1.25


@pytest.mark.parametrize("b,c,d", [(2, 2, 2), (1, 1, 0.5)])
def test_threshold_is_inclusive_even_for_a_repeating_prediction(b, c, d):
    source, target = _pair(3, b), _pair(c, d)
    result = _compare(source, target).results["multiplicative"]
    assert result.prediction.value == b * c / 3
    assert result.error.bounds == (1.5, 1.5)
    assert result.status == "within_tolerance"
    below = _compare(source, target, nextafter(1.5, 0))
    assert below.results["multiplicative"].status == "outside_tolerance"


def test_missing_and_unbounded_measurements_retain_available_evidence():
    source, target = _pair(2, 3), _pair(4, 6)
    without_d = _compare(source, replace(target, with_probe=None))
    assert without_d.match.status == "incomplete"
    assert without_d.match.missing == ("target.with_probe",)
    full = _compare(source, target)
    for name, row in without_d.results.items():
        assert row.prediction == full.results[name].prediction
        assert row.error is None and row.status == "missing_conditions"
    without_b = _compare(replace(source, with_probe=None), target)
    assert without_b.results["baseline"] == full.results["baseline"]
    assert without_b.results["additive"].prediction is None
    assert without_b.results["multiplicative"].target_effect.value == 1.5
    point = _compare(_pair(2, 3, width=None), target)
    assert point.match.status == "compatible"
    assert point.results["baseline"].status == "within_tolerance"
    for name in ("additive", "multiplicative"):
        row = point.results[name]
        assert row.prediction.bounds is None
        assert row.error is not None and row.error.bounds is None
        assert row.status == "unresolved"
    empty = _compare(_pair(None, None), _pair(None, None))
    assert len(empty.match.missing) == 4
    assert all(r.status == "missing_conditions" for r in empty.results.values())


@pytest.mark.parametrize(
    "field", ["target", "probe", "endpoint", "intervention", "conditions", "site_id"]
)
def test_wrong_assay_context_prevents_comparison_even_with_a_missing_control(field):
    source, target = _pair(1, 2), _pair(1, None)
    target = replace(target, assay=replace(target.assay, **{field: "other"}))
    report = _compare(source, target)
    assert report.match.status == "incompatible"
    assert report.match.mismatches == (field,)
    assert report.match.missing == ("target.with_probe",)
    assert not report.results and report.contrast is None
    assert report.target is target


def test_units_normalization_and_kind_are_distinct_match_requirements():
    source = _pair(1, 2)
    target = replace(_pair(1, 2, unit="1/min", kind="additive"), normalization_id="B")
    assert _compare(source, target).match.mismatches == (
        "unit",
        "normalization_id",
        "kind",
    )
    with pytest.raises(ValueError, match="assay unit"):
        replace(source, without_probe=target.without_probe)
    with pytest.raises(ValueError, match="normalization"):
        replace(source, normalization_id=" ")


def test_undefined_odds_and_impossible_addition_do_not_suppress_other_scales():
    tol = ThermodynamicQuantity(0.1, _ONE)
    first = _pair(0.2, 0.8, kind="fraction", unit=_ONE)
    second = _pair(0.8, 0.9, kind="fraction", unit=_ONE)
    result = compare_response_scales(first, second, tolerance=tol)
    assert result.results["additive"].status == "outside_domain"
    assert result.results["additive"].prediction.value == 1.4
    assert result.results["additive"].error is None
    assert result.results["odds"].prediction.value == pytest.approx(64 / 65)
    for a, b, width in ((0, 0.2, 0), (0.8, 1, 0), (0.1, 0.2, 0.1)):
        edge = _pair(a, b, kind="fraction", unit=_ONE, width=width)
        result = compare_response_scales(edge, second, tolerance=tol)
        assert edge.factor() is None
        assert result.results["odds"].status == "undefined_odds"
        assert result.results["odds"].prediction is None
        assert result.results["additive"].prediction is not None
    negative = _compare(_pair(5, 1), _pair(3, 2))
    assert negative.results["additive"].status == "outside_domain"
    assert negative.results["multiplicative"].prediction.value == 0.6


@pytest.mark.parametrize(
    "kind,unit,a,b,width",
    [
        ("unknown", _ONE, 1, 2, 0),
        ("positive", _ONE, 1, 0, 0),
        ("positive", "1/s", 1, 2, 1),
        ("fraction", "percent", 0.2, 0.4, 0),
        ("fraction", _ONE, 0.2, 1.1, 0),
        ("fraction", _ONE, 0.1, 0.8, 0.15),
    ],
)
def test_invalid_domains(kind, unit, a, b, width):
    with pytest.raises(ValueError):
        _pair(a, b, kind=kind, unit=unit, width=width)


@pytest.mark.parametrize(
    "metric,limit",
    [
        ("absolute", ThermodynamicQuantity(1, "1/min")),
        ("absolute", ThermodynamicQuantity(-1, "1/s")),
        ("fold", ThermodynamicQuantity(1.5, _ONE, (1, 2))),
        ("fold", ThermodynamicQuantity(0.5, _ONE)),
        ("fold", ThermodynamicQuantity(2, "1/s")),
        ("relative", ThermodynamicQuantity(2, _ONE)),
    ],
)
def test_metric_and_fixed_tolerance_must_match(metric, limit):
    pair = _pair(1, 2)
    with pytest.raises(ValueError):
        compare_response_scales(pair, pair, tolerance=limit, error_metric=metric)


def test_factor_inverse_units_and_numerical_limits():
    pair = _pair(2, 4, width=0.5)
    inverse = pair.factor(inverse=True)
    assert inverse == ThermodynamicQuantity(0.5, _ONE, (1.5 / 4.5, 2.5 / 3.5))
    with pytest.raises(TypeError, match="boolean"):
        pair.factor(inverse=1)
    with pytest.raises(ValueError, match="numerical range"):
        _pair(1e-300, 1e300).factor()
    with pytest.raises(ValueError, match="underflow"):
        _pair(1e300, 1e-300).factor()
    with pytest.raises(ValueError, match="positive response"):
        _compare(replace(pair, kind="additive"), pair)
