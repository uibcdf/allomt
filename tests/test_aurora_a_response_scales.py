import json
from dataclasses import replace
from itertools import product
from math import exp, log
from pathlib import Path
from runpy import run_path

import pytest

from allomt import ThermodynamicQuantity, compare_response_scales

_ROOT = Path(__file__).resolve().parents[1]
_REPLAY = run_path(str(_ROOT / "examples/replay_aurora_a_response_scales.py"))
_RUN = _REPLAY["run"]


@pytest.mark.parametrize("key", ["ap", "apparent"])
def test_range_decisions_stay_separate_from_the_registered_point_test(key):
    protocol = json.loads(_REPLAY["_PROTOCOL"].read_bytes())
    observation = json.loads(_REPLAY["_OBSERVATIONS"].read_bytes())["rates"][key]
    unit = _REPLAY["_UNITS"][key]
    source, target = _REPLAY["_rate_pairs"](protocol["rates"][key], unit)
    d = _REPLAY["_read"](observation, unit, observation["provenance"])
    report = compare_response_scales(
        source,
        replace(target, with_probe=d),
        tolerance=ThermodynamicQuantity(**protocol["limit"]),
        error_metric="fold",
    )
    assert report.results["additive"].status == "unresolved"
    assert report.results["multiplicative"].status == "outside_tolerance"
    assert _RUN(score=True)["rates"][key]["qualifier"] is None


def _check(q, unit, point, lo, hi):
    assert q["unit"] == unit
    assert q["value"] == pytest.approx(point)
    assert q["bounds"] == pytest.approx((lo, hi))


@pytest.mark.parametrize(
    "key,unit,points,errors",
    [
        ("ap", "1/s", (0.01, 0.5, 1.0, 2.3), (0.005, 0.1, 0.2, 0.2)),
        ("apparent", "1/min", (0.0016, 0.028, 1.1, 1.9), (0.0002, 0.004, 0.2, 0.3)),
    ],
)
def test_catalytic_rates_against_printed_values_and_all_corners(
    key, unit, points, errors
):
    report = _RUN(score=True)
    row = report["rates"][key]
    assert report["complete"] is True
    assert report["common_qualifier"] is None
    assert row["qualifier"] is None
    assert report["limit"] == {"value": 1.5, "unit": "dimensionless"}
    a, b, c, d = points
    _check(row["observation"], unit, d, d - errors[3], d + errors[3])
    intervals = [(p - e, p + e) for p, e in zip(points, errors, strict=True)]
    corners = list(product(*intervals))
    for method, predict in {
        "baseline": lambda x, y, z: z,
        "additive": lambda x, y, z: z + (y - x),
        "multiplicative": lambda x, y, z: (y / x) * z,
    }.items():
        estimates = [predict(x, y, z) for x, y, z, _ in corners]
        fold = [
            exp(abs(log(p / w)))
            for p, (_, _, _, w) in zip(estimates, corners, strict=True)
        ]
        point = predict(a, b, c)
        _check(
            report["forecasts"][key][method],
            unit,
            point,
            min(estimates),
            max(estimates),
        )
        _check(
            row["fold_errors"][method],
            "dimensionless",
            exp(abs(log(point / d))),
            min(fold),
            max(fold),
        )
    diff = [w - z - y + x for x, y, z, w in corners]
    _check(row["increment_difference"], unit, d - c - b + a, min(diff), max(diff))
    assert min(diff) > 0
    ratios = row["rate_ratios"]
    assert ratios["source"]["value"] == pytest.approx(b / a)
    assert ratios["target"]["value"] == pytest.approx(d / c)
    assert ratios["source"]["bounds"][0] > ratios["target"]["bounds"][1]
    scores = row["fold_errors"]
    assert 1.5 < scores["additive"]["value"] < scores["baseline"]["value"]
    assert scores["additive"]["bounds"][0] < 1.5 < scores["multiplicative"]["bounds"][0]


@pytest.mark.parametrize(
    "key,points,errors",
    [
        ("tmr", (46, 56, 77, 86), (2, 4, 1, 2)),
        ("ir", (25, 59, 40, 85), (0.5,) * 4),
    ],
)
def test_odds_against_logit_shift_and_rounding(key, points, errors):
    history = _RUN(score=True)["retrospective_fractions"]
    assert set(history) == {"tmr", "ir"}
    row = history[key]

    def logit(p):
        return log(p / (100 - p))

    def forecast(x, y, z):
        return 1 / (1 + exp(logit(x) - logit(y) - logit(z)))

    a, b, c, d = points
    intervals = [(p - e, p + e) for p, e in zip(points, errors, strict=True)]
    estimates = [forecast(x, y, z) for x, y, z in product(*intervals[:3])]
    _check(
        row["predictions"]["odds"],
        "dimensionless",
        forecast(a, b, c),
        min(estimates),
        max(estimates),
    )
    assert row["odds_ratios"]["source"]["value"] == pytest.approx(
        exp(logit(b) - logit(a))
    )
    assert row["odds_ratios"]["target"]["value"] == pytest.approx(
        exp(logit(d) - logit(c))
    )
    assert row["absolute_errors"]["additive"]["value"] == pytest.approx(
        abs(d - c - b + a) / 100
    )
    assert row["absolute_errors"]["odds"]["value"] == pytest.approx(
        abs(forecast(a, b, c) - d / 100)
    )
    low = row["absolute_errors"]["odds"]["bounds"][0]
    assert low == pytest.approx(0 if key == "tmr" else 0.09)


def _alternative(tmp_path, ap, apparent):
    data = json.loads(_REPLAY["_OBSERVATIONS"].read_bytes())
    for key, value in (("ap", ap), ("apparent", apparent)):
        if value is None:
            del data["rates"][key]
        else:
            data["rates"][key].update(
                value=value, bounds=[value, value], provenance="synthetic"
            )
    path = tmp_path / "outcomes.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    return _RUN(score=True, observations_path=path)


def test_no_observation_access_or_change_to_forecasts(tmp_path):
    masked = _RUN(observations_path=tmp_path / "absent")
    assert "rates" not in masked and "retrospective_fractions" not in masked
    for ap, apparent, winner in (
        (1.49, 1.1264, "additive"),
        (50, 19.25, "multiplicative"),
        (1.49, 19.25, None),
        (1.49, None, None),
        (1, 1.1, None),
    ):
        changed = _alternative(tmp_path, ap, apparent)
        assert "post_hoc_atp" not in changed
        assert changed["forecasts"] == masked["forecasts"]
        assert changed["common_qualifier"] == winner
        assert changed["complete"] is (apparent is not None)
    assert _RUN(score=True)["forecasts"] == masked["forecasts"]


def test_inclusive_fold_threshold_and_strict_ties(tmp_path):
    at = _alternative(tmp_path, 2.235, 1.6896)
    assert at["common_qualifier"] == "additive"
    assert at["rates"]["ap"]["fold_errors"]["additive"]["value"] == 1.5
    assert _alternative(tmp_path, 2.2351, 1.6896)["common_qualifier"] is None
    for other in ("baseline", "multiplicative"):
        scores = dict(baseline=2, additive=1.25, multiplicative=2)
        scores[other] = scores["additive"]
        assert _REPLAY["_qualifier"](scores, 1.5) is None


@pytest.mark.parametrize(
    "unit,value,bounds,expected",
    [
        ("1/s", 1, [0, 2], "1/s"),
        ("1/s", 1, [1, 2], "1/min"),
        ("dimensionless", 0.5, [0.1, 1], "dimensionless"),
        ("dimensionless", 0.5, [0, 0.8], "dimensionless"),
        ("percent", 85, [80, 90], "dimensionless"),
        ("1/s", 1, None, "1/s"),
        ("1/s", 1, [0.4, 0.6], "1/s"),
    ],
)
def test_unsupported_scales_and_ranges(unit, value, bounds, expected):
    with pytest.raises(ValueError):
        _REPLAY["_read"](dict(value=value, unit=unit, bounds=bounds), expected, "test")


def test_no_silent_changes_to_historical_inputs(tmp_path):
    path = tmp_path / "changed.json"
    path.write_bytes(_REPLAY["_PROTOCOL"].read_bytes() + b" ")
    with pytest.raises(ValueError, match="changed input"):
        _REPLAY["_pinned"](path, _REPLAY["_PIN"])


@pytest.mark.parametrize(
    "pair,rate,km",
    [
        ("source_pair", ((0.0016, 0.0002), (0.028, 0.004)), ((157, 12), (76, 6))),
        ("target_pair", ((1.1, 0.2), (1.9, 0.3)), ((53, 1), (2.2, 0.2))),
    ],
)
def test_post_hoc_efficiency_from_the_two_apparent_turnovers_and_atp_km(pair, rate, km):
    assert "post_hoc_atp" not in _RUN()
    evidence = _RUN(score=True)["post_hoc_atp"]
    assert all(q["unit"] == "micromolar" for q in evidence["atp_km"].values())
    (r0, _), (r1, _) = rate
    (k0, _), (k1, _) = km
    result = evidence[pair]
    assert result["inverse_km_ratio"]["value"] == pytest.approx(k0 / k1)
    intervals = [(p - e, p + e) for p, e in (*rate, *km)]
    folds = [(y / v) / (x / u) for x, y, u, v in product(*intervals)]
    _check(
        result["apparent_efficiency_ratio"],
        "dimensionless",
        (r1 / k1) / (r0 / k0),
        min(folds),
        max(folds),
    )
