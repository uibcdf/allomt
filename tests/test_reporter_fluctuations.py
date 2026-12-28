"""Check the population and conditional components of a reporter response."""

from dataclasses import replace
from itertools import permutations, product
from math import fsum
from pathlib import Path
from runpy import run_path
from statistics import mean, pvariance

import pytest

from allomt import (
    ReporterMoments,
    StatePopulation,
    StatePopulationContext,
    StateReporterMoments,
    ThermodynamicQuantity,
    decompose_reporter_fluctuations,
)

A = StatePopulationContext("target", "A", "x < 0", "fixed buffer")
B = replace(A, state="B", state_definition="x >= 0")


def _row(state, ligand, fraction, center, variance):
    population = StatePopulation(
        state, ligand, ThermodynamicQuantity(fraction, "dimensionless"), "source"
    )
    return StateReporterMoments(
        population, "normalized reporter", center, variance, "moments"
    )


def _compare(rows):
    return decompose_reporter_fluctuations(modulator="M", observations=rows)


def _components(result):
    return (
        result.population_contribution,
        result.within_state_contribution,
        result.state_mean_contribution,
    )


@pytest.fixture
def example(monkeypatch):
    directory = Path(__file__).resolve().parents[1] / "examples"
    monkeypatch.syspath_prepend(str(directory))
    return run_path(str(directory / "compare_reporter_fluctuations.py"))


def test_same_marginal_change_has_different_explanations(example):
    results = example["run"]()
    for key, expected in {
        "F": (0, 3, 0),
        "redistribution": (3, 0, 0),
        "separation": (0, 0, 3),
    }.items():
        result = results[key]
        assert result.reference.mean == result.treated.mean == 0
        assert (result.reference.variance, result.treated.variance) == (1, 4)
        assert _components(result) == expected
        assert result.reweighted_reference.variance == 1 + expected[0]
    for key in ("M", "P", "K", "N"):
        assert _components(results[key]) == (0, 0, 0)
    cancellation = results["cancellation"]
    assert cancellation.reference.variance == cancellation.treated.variance == 4
    assert cancellation.variance_change == cancellation.mean_change == 0
    assert _components(cancellation) == (0, -3, 3)


def test_exact_exchange_keeps_each_pair_together(example):
    assert example["paired_control"]() == {
        "differences": (1, 2, 3, 4, 5, 6),
        "assignments": 64,
        "aligned_tail": 2,
        "scrambled_tail": 64,
    }


def test_complete_two_state_grid_against_explicit_reporter_samples(example):
    # Expand each state into equally weighted observations. All 27 conditions
    # use dyadic inputs, so the 729 pairwise identities can be checked exactly.
    cases = []
    for b, centers, widths in product(
        (0.25, 0.5, 0.75), ((0, 0), (-1, 1), (1, 2)), ((0, 1), (1, 1), (1, 2))
    ):
        samples = []
        for p, m, w in zip((1 - b, b), centers, widths, strict=True):
            samples.extend([m - w, m + w] * int(4 * p))
        condition = example["Condition"](b, centers, tuple(w**2 for w in widths))
        cases.append((condition, pvariance(samples)))
    for (before, v0), (after, v1) in product(cases, repeat=2):
        result = example["_compare"](before, after)
        assert fsum(_components(result)) == result.variance_change == v1 - v0


def test_mixed_case_matches_independently_pooled_samples(example):
    result = example["run"]()["mixed"]
    reference = [-1, 1] * 3 + [1, 3]
    treated = [-1, 1] * 2 + [1, 3, 5, 7] * 3
    reweighted = [-1, 1] + [1, 3] * 3
    for moments, sample in (
        (result.reference, reference),
        (result.treated, treated),
        (result.reweighted_reference, reweighted),
    ):
        assert moments.mean == mean(sample)
        assert moments.variance == pvariance(sample)
        assert (
            moments.within_state_variance + moments.between_state_variance
            == moments.variance
        )
    assert _components(result) == (1, 2, 2.25)
    assert result.mean_change == 2.5
    assert result.variance_change == 5.25 == sum(_components(result))
    # Reweighting alone leaves the variance unchanged in the forward order.
    assert result.reweighted_reference.variance == result.reference.variance
    assert result.population_contribution != 0


def test_reversal_and_input_order_preserve_matched_state_identity(example):
    for result in example["run"]().values():
        rows = result.observations
        shuffled = rows[3], rows[0], rows[2], rows[1]
        assert _compare(iter(shuffled)) == replace(result, observations=shuffled)
        reverse = _compare(
            replace(
                r,
                population=replace(
                    r.population,
                    modulator="M" if r.population.modulator is None else None,
                ),
            )
            for r in shuffled
        )
        assert (reverse.reference, reverse.treated) == (
            result.treated,
            result.reference,
        )
        assert reverse.variance_change == -result.variance_change
        assert reverse.mean_change == -result.mean_change
        assert _components(reverse) == tuple(-v for v in _components(result))


def test_single_state_and_uniform_translation():
    point = _compare([_row(A, None, 1, 3, 0), _row(A, "M", 1, 5, 2)])
    assert point.reference == ReporterMoments(3, 0, 0, 0)
    assert _components(point) == (0, 2, 0)
    shift = _compare(
        [
            _row(A, None, 0.5, -1, 1),
            _row(B, None, 0.5, 1, 1),
            _row(A, "M", 0.5, 4, 1),
            _row(B, "M", 0.5, 6, 1),
        ]
    )
    assert shift.mean_change == 5
    assert _components(shift) == (0, 0, 0)


def test_invariance_to_large_common_offset_and_state_subdivision(example):
    result = example["run"]()["mixed"]
    translated = _compare(replace(r, mean=2**52 + r.mean) for r in result.observations)
    assert translated.mean_change == result.mean_change
    assert translated.variance_change == result.variance_change
    assert _components(translated) == _components(result)
    split = []
    for row in result.observations:
        pop = row.population
        if pop.context.state == "B":
            split.append(row)
            continue
        for name, definition in (("A1", "x < -1"), ("A2", "-1 <= x < 0")):
            part = replace(
                pop,
                context=replace(pop.context, state=name, state_definition=definition),
                estimate=ThermodynamicQuantity(pop.estimate.value / 2, "dimensionless"),
            )
            split.append(replace(row, population=part))
    assert _compare(split) == replace(result, observations=tuple(split))


def test_three_states_agree_with_enumerating_all_six_orders_of_replacement():
    c = replace(A, state="C", state_definition="x >= 1")
    b = replace(B, state_definition="0 <= x < 1")
    result = _compare(
        [
            _row(A, None, 0.2, 1, 0),
            _row(b, None, 0.3, 3, 4),
            _row(c, None, 0.5, 2, 1),
            _row(c, "M", 0.1, 6, 1),
            _row(A, "M", 0.7, -2, 5),
            _row(b, "M", 0.2, 1, 0),
        ]
    )
    assert fsum(_components(result)) == pytest.approx(result.variance_change)

    # Independent calculation from raw second moments and all three factors.
    def variance(p, v, m):
        center = sum(w * x for w, x in zip(p, m, strict=True))
        second = sum(w * (s + x**2) for w, s, x in zip(p, v, m, strict=True))
        return second - center**2

    before = [(0.2, 0.3, 0.5), (0, 4, 1), (1, 3, 2)]
    after = [(0.7, 0.2, 0.1), (5, 0, 1), (-2, 1, 6)]
    increments = [[], [], []]
    for order in permutations(range(3)):
        current = before.copy()
        for factor in order:
            previous = variance(*current)
            current[factor] = after[factor]
            increments[factor].append(variance(*current) - previous)
    assert _components(result) == pytest.approx(tuple(map(mean, increments)))


def test_matching_and_normalization():
    a, b = _row(A, None, 0.5, 1, 1), _row(B, None, 0.5, 2, 1)
    am, bm = _row(A, "M", 0.5, 1, 1), _row(B, "M", 0.5, 2, 1)
    with pytest.raises(ValueError, match="nonempty"):
        _compare([])
    with pytest.raises(TypeError, match="StateReporterMoments"):
        _compare([a, b, am, None])
    with pytest.raises(ValueError, match="state set"):
        _compare([a, b, am])
    with pytest.raises(ValueError, match="duplicate"):
        _compare([a, b, am, am, bm])
    with pytest.raises(ValueError, match="named modulator"):
        _compare([a, b, am, _row(B, "other", 0.5, 2, 1)])
    with pytest.raises(ValueError, match="same reporter"):
        _compare([a, b, am, replace(bm, reporter="other")])
    with pytest.raises(ValueError, match="sum to one"):
        _compare([a, b, am, _row(B, "M", 0.49, 2, 1)])
    normalized = _compare([a, b, am, _row(B, "M", 0.5 + 1e-14, 2, 1)])
    assert normalized.treated.mean == pytest.approx(1.5)


@pytest.mark.parametrize(
    "field, value",
    [
        ("target", "other"),
        ("conditions", "other"),
        ("probe", "P"),
        ("temperature", ThermodynamicQuantity(300, "K")),
        ("state_definition", "other"),
    ],
)
def test_reject_mismatched_context_or_definitions(field, value):
    with pytest.raises(ValueError, match="context|definitions"):
        _compare(
            [_row(A, None, 1, 0, 1), _row(replace(A, **{field: value}), "M", 1, 0, 1)]
        )


def test_invalid_moments_and_population_evidence():
    row = _row(A, None, 1, 0, 1)
    for field, value in (
        ("mean", float("nan")),
        ("variance", float("inf")),
        ("variance", -1),
        ("mean", True),
        ("reporter", " "),
        ("provenance", ""),
    ):
        with pytest.raises(ValueError, match=field):
            replace(row, **{field: value})
    with pytest.raises(TypeError, match="StatePopulation"):
        replace(row, population=None)
    with pytest.raises(ValueError, match="positive"):
        _row(B, None, 0, 1, 1)
    bounded = replace(
        row.population, estimate=ThermodynamicQuantity(1, "dimensionless", (0.9, 1))
    )
    with pytest.raises(ValueError, match="point"):
        replace(row, population=bounded)
    with pytest.raises(ValueError, match="distinct"):
        _compare([_row(replace(A, probe="M"), None, 1, 0, 1)])
    with pytest.raises(ValueError, match="modulator"):
        decompose_reporter_fluctuations(modulator="", observations=[row])


@pytest.mark.parametrize("scale", [1e-300, 1e300])
def test_reject_unrepresentable_variance(scale):
    with pytest.raises(ValueError, match="floating-point range"):
        _compare(
            [
                _row(s, ligand, 0.5, m, 0)
                for ligand in (None, "M")
                for s, m in ((A, -scale), (B, scale))
            ]
        )
