"""Regression checks for the published backgrounds in MolI/allomt#34."""

import json
from pathlib import Path
from runpy import run_path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_REPLAY = run_path(str(_ROOT / "examples/replay_response_transfer_panel.py"))
_RUN = _REPLAY["run"]
_PROTOCOL = json.loads(_REPLAY["_PROTOCOL"].read_bytes())


def test_forecasts_reproduce_the_registered_values_without_opening_d(monkeypatch):
    scored = _RUN(score=True)
    original = Path.read_bytes

    def no_outcomes(path):
        assert path != _REPLAY["_OUTCOMES"]
        return original(path)

    monkeypatch.setattr(Path, "read_bytes", no_outcomes)
    forecast = _RUN()
    assert forecast["observations_sha256"] is None
    assert len(forecast["cases"]) == 7
    for key, row in forecast["cases"].items():
        assert row["observation"] is None
        assert row["match"]["missing"] == ("target.with_probe",)
        observed = scored["cases"][key]
        assert observed["match"]["status"] == "compatible"
        expected = _PROTOCOL["cases"][key]["forecast"]
        assert row["scales"].keys() == expected.keys()
        for name, result in row["scales"].items():
            assert result["prediction"] == expected[name]
            for field in ("prediction", "prediction_range"):
                assert result[field] == observed["scales"][name][field]
            for field in ("point_error", "point_pass", "error_range"):
                assert result[field] is None


@pytest.mark.parametrize(
    "key,mean,passes",
    [
        ("m4_300", 85.3804564492858, {"additive"}),
        ("m4_3000", 100.333295889939, set()),
        ("bina_15", 0.53688, {"additive", "odds"}),
        ("bina_0", 0.02653, {"odds"}),
        ("mni_15", 0.01952, {"odds"}),
        ("mni_0", 0.00903, set()),
        ("pkm2_phe", 324.7, set()),
    ],
)
def test_errors_and_strict_improvement_over_the_control(key, mean, passes):
    row = _RUN(score=True)["cases"][key]
    assert row["observation"]["mean"] == mean
    scales = row["scales"]
    assert {name for name, s in scales.items() if s["point_pass"]} == passes
    for name, result in scales.items():
        p = result["prediction"]
        if key.startswith("mni_") and name == "additive":
            assert p < 0
            assert result["point_error"] is result["point_pass"] is None
            assert result["range_status"] == "outside_domain"
            continue
        expected = max(p / mean, mean / p) if key == "pkm2_phe" else abs(p - mean)
        assert result["point_error"] == pytest.approx(expected)
        if name != "baseline":
            assert result["point_pass"] is (name in passes)


def test_signed_response_is_neither_bounded_by_100_nor_a_fraction():
    rows = _RUN(score=True)["cases"]
    low = rows["m4_300"]["scales"]["additive"]
    high = rows["m4_3000"]["scales"]["additive"]
    assert low["range_status"] == "unresolved"
    assert low["error_range"] == pytest.approx((0, 16.993946695884))
    assert high["prediction"] > 100
    assert high["range_status"] == "outside_tolerance"
    assert high["error_range"] == pytest.approx((13.212886409625, 42.536942065144))


@pytest.mark.parametrize("probe", ["bina", "mni"])
def test_finite_point_odds_survive_an_unbounded_sensitivity_case(probe):
    rows = _RUN(score=True)["cases"]
    zero = rows[f"{probe}_0"]["scales"]
    mid = rows[f"{probe}_15"]["scales"]
    assert zero["baseline"]["prediction_range"][0] == 0
    assert zero["odds"]["prediction"] > 0
    assert zero["odds"]["range_status"] == "undefined_odds"
    assert zero["odds"]["prediction_range"] is zero["odds"]["error_range"] is None
    assert mid["odds"]["range_status"] == "unresolved"
    lo, hi = mid["odds"]["error_range"]
    assert lo < 0.05 < hi


def test_pkm2_factor_meets_the_point_limit_but_loses_to_the_control():
    scales = _RUN(score=True)["cases"]["pkm2_phe"]["scales"]
    factor = scales["multiplicative"]
    assert scales["baseline"]["range_status"] == "within_tolerance"
    assert scales["baseline"]["point_error"] < factor["point_error"] < 1.5
    assert scales["additive"]["point_error"] > 1.5
    assert factor["range_status"] == "unresolved"
    assert factor["point_pass"] is False


@pytest.mark.parametrize("path", ["_PROTOCOL", "_OUTCOMES"])
def test_modified_inputs_are_refused(tmp_path, monkeypatch, path):
    changed = tmp_path / "changed.json"
    changed.write_bytes(_REPLAY[path].read_bytes() + b" ")
    monkeypatch.setitem(_RUN.__globals__, path, changed)
    with pytest.raises(ValueError, match="changed input"):
        _RUN(score=True)
