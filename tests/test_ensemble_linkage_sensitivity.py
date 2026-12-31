from dataclasses import asdict, replace
from fractions import Fraction
from math import inf, nextafter
from pathlib import Path

import pytest

import allomt

CONTEXT = allomt.BindingCycleContext(
    "population bounds", "control", allomt.ThermodynamicQuantity(300, "K"), "1 mol/L"
)


def _assess(states):
    return allomt.assess_ensemble_linkage_sensitivity(
        CONTEXT,
        modulator="M",
        probe="P",
        states=states,
        population_provenance="Declared pair of population vectors",
    )


def _state(name, start, end, m, p):
    return allomt.EnsemblePopulationState(name, name, start, end, m, p, "synthetic")


@pytest.fixture
def example(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import check_linkage_population_bounds

    return check_linkage_population_bounds


def test_missing_state_can_change_direction_and_peak_inside_the_interval(example):
    def exact(mass):
        return (4 + 252 * mass) / (Fraction(5, 2) + Fraction(27, 2) * mass) ** 2

    assert exact(Fraction(1, 81)) == 1
    result = example.run()
    ranges = {
        "low_mass": (Fraction(16, 25), exact(Fraction(1, 128)), "weakened"),
        "across_threshold": (Fraction(16, 25), Fraction(49, 24), "unresolved"),
        "above_threshold": (exact(Fraction(1, 32)), Fraction(49, 24), "enhanced"),
    }
    assert exact(Fraction(29, 189)) == Fraction(49, 24)
    for name, (minimum, maximum, direction) in ranges.items():
        model = result[name]
        lo, hi = model.association_bounds
        assert Fraction(lo) <= minimum < Fraction(nextafter(lo, inf))
        assert Fraction(nextafter(hi, -inf)) < maximum <= Fraction(hi)
        assert model.direction == direction
    crossing = result["across_threshold"]
    assert crossing.endpoint_ratios == (16 / 25, 4288 / 2209)
    assert crossing.association_bounds[1] > max(crossing.endpoint_ratios)
    assert crossing.states[-1].start_population == 0
    assert crossing.population_provenance
    touch = result["touching_neutrality"]
    assert touch.association_bounds[0] == touch.endpoint_ratios[0] == 1
    assert 1 < touch.association_bounds[1]
    assert touch.direction == "unresolved"


def test_both_endpoints_can_weaken_while_an_internal_mixture_enhances():
    result = _assess(
        [
            _state("A", 0.5, 0, 1, 4),
            _state("B", 0.5, 0, 4, 1),
            _state("C", 0, 0.5, 16, 19),
            _state("D", 0, 0.5, 19, 16),
        ]
    )
    assert max(result.endpoint_ratios) < 1
    assert result.association_bounds[1] >= 1.54
    assert result.direction == "unresolved"


def test_pure_endpoints_can_hide_weakened_linkage():
    result = _assess([_state("A", 1, 0, 1, 4), _state("B", 0, 1, 4, 1)])
    assert result.endpoint_ratios == (1, 1)
    assert result.association_bounds == (nextafter(0.64, -inf), 1)
    assert result.direction == "unresolved"


def test_reversing_endpoints_and_ligand_roles_preserves_the_range(example):
    first = example.compare(0, 0.25)
    second = _assess(
        replace(
            row,
            start_population=row.end_population,
            end_population=row.start_population,
            modulator_factor=row.probe_factor,
            probe_factor=row.modulator_factor,
        )
        for row in reversed(first.states)
    )
    assert second.association_bounds == first.association_bounds
    assert second.endpoint_ratios == first.endpoint_ratios[::-1]
    assert first.direction == second.direction
    assert asdict(first)["states"][0]["state"] == "A"


@pytest.mark.parametrize("scale", [1e-250, 1e250])
def test_scale_invariance_and_point_agreement_with_normalization(example, scale):
    segment = example.compare(0.25, 0.25)
    states = [
        replace(
            row,
            modulator_factor=row.modulator_factor * scale,
            probe_factor=row.probe_factor * scale,
        )
        for row in segment.states
    ]
    states[0] = replace(states[0], start_population=states[0].start_population - 1e-14)
    result = _assess(states)
    point = allomt.predict_ensemble_linkage(
        CONTEXT,
        modulator="M",
        probe="P",
        states=[
            allomt.EnsembleBindingState(
                row.state,
                row.definition,
                row.start_population,
                row.modulator_factor,
                row.probe_factor,
                row.provenance,
            )
            for row in states
        ],
    )
    assert result.endpoint_ratios[0] == point.association_ratio
    assert result.association_bounds == pytest.approx(segment.association_bounds)
    assert result.direction == "enhanced"


@pytest.mark.parametrize(
    "other_probe, direction, bounds",
    [
        (False, "weakened", (nextafter(1, 0), 1)),
        (True, "enhanced", (1, nextafter(1, inf))),
    ],
)
def test_direction_uses_exact_sign_even_when_nearest_ratio_is_one(
    other_probe, direction, bounds
):
    k = nextafter(1.0, inf)
    a, b = (1, k) if other_probe else (k, 1)
    result = _assess([_state("A", 0.5, 0.5, 1, a), _state("B", 0.5, 0.5, k, b)])
    assert result.endpoint_ratios == (1, 1)
    assert result.association_bounds == bounds
    assert result.direction == direction


def test_neutrality_with_a_constant_binding_factor_and_changing_populations():
    result = _assess([_state("A", 1, 0.125, 2, 4), _state("B", 0, 0.875, 2, 10)])
    assert result.association_bounds == result.endpoint_ratios == (1, 1)
    assert result.direction == "neutral"


@pytest.mark.parametrize(
    "row, other, message",
    [
        (_state("a", 0.5, 0.5, 1, 1), None, "EnsemblePopulationState"),
        (_state("a", 0.5, 0.5, 1, 1), _state("a", 0.5, 0.5, 1, 1), "unique"),
        (_state("a", 0.5, 0.4, 1, 1), _state("b", 0.5, 0.5, 1, 1), "end_population"),
        (
            _state("a", 0.5, 0.5, 1e300, 1e-300),
            _state("b", 0.5, 0.5, 1e-300, 1e300),
            "underflow",
        ),
        (
            _state("a", 1, 1, 1e-15, 1e-15),
            _state("b", 0, 1e-310, 1e300, 1e300),
            "exceed",
        ),
    ],
)
def test_rejects_invalid_or_unrepresentable_segments(row, other, message):
    with pytest.raises((ValueError, TypeError), match=message):
        _assess([row, other])


@pytest.mark.parametrize(
    "field, value",
    [
        ("start_population", -0.01),
        ("end_population", 1.01),
        ("end_population", True),
        ("modulator_factor", 0),
        ("probe_factor", float("nan")),
        ("provenance", ""),
    ],
)
def test_state_validation(field, value):
    with pytest.raises(ValueError, match=field):
        replace(_state("A", 1, 1, 1, 1), **{field: value})


def test_credit_records_only_executed_state_reweighting(example):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("population bounds"), allomt.attribution():
        with pytest.raises(ValueError, match="at least one"):
            _assess([])
        assert ackredit.get_attribution().to_dict()["items"] == []
        results = example.run()
        joint = ackredit.get_attribution().to_dict()["items"]
    ids = {"doi:10.1073/pnas.1120519109"}
    assert {item["id"] for item in joint} == ids
    for result in results.values():
        assert result.attribution["status"] == "recorded"
        assert {item["id"] for item in result.attribution["ackredit"]["items"]} == ids
        assert result.attribution["uses"][0]["roles"] == ["scientific_criterion"]
