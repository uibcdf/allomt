"""Analytical information, cost and model-support checks for experiment choice."""

from dataclasses import replace
from math import log2

import pytest

import allomt as allo


def context():
    return allo.AllostericMechanismQuestion(
        "synthetic receptor", "WT", "modulator", "active site", "matched preparations"
    )


def hypotheses(prior=(0.5, 0.5)):
    return tuple(
        allo.AllostericHypothesis(key, description, p, "analytic control")
        for key, description, p in zip(
            ("population", "exchange"),
            ("population shift", "faster exchange"),
            prior,
            strict=True,
        )
    )


def measurement(name, rows=((1, 0), (0, 1)), *, cost=1, outcomes=("low", "high")):
    return allo.MechanismMeasurement(
        name,
        "declared categorical readout",
        outcomes,
        tuple(
            allo.MeasurementLikelihood(key, row)
            for key, row in zip(("population", "exchange"), rows, strict=True)
        ),
        cost,
        "slots",
        "analytic likelihoods, no fitted biological observation",
    )


def run(*measurements, budget=1, prior=(0.5, 0.5)):
    return allo.plan_mechanism_measurement(
        context(),
        hypotheses=hypotheses(prior),
        measurements=measurements,
        budget=budget,
        cost_unit="slots",
    )


def test_perfect_and_uninformative_experiments_have_known_information():
    result = run(measurement("same", ((0.2, 0.8), (0.2, 0.8))), measurement("resolve"))
    assert result.prior_entropy_bits == 1
    assert result.selected_measurement_id == "resolve"
    same, resolve = result.candidates
    assert same.information_bits == 0
    assert same.outcomes[0].posterior == (0.5, 0.5)
    assert resolve.information_bits == 1
    assert resolve.expected_entropy_bits == 0
    assert [outcome.posterior for outcome in resolve.outcomes] == [(1, 0), (0, 1)]


def test_noise_and_failed_acquisition_reduce_information():
    result = run(
        measurement("noisy", ((0.9, 0.1), (0.1, 0.9))),
        measurement(
            "half_unavailable",
            ((0.5, 0, 0.5), (0, 0.5, 0.5)),
            outcomes=("a", "b", "failed"),
        ),
    )
    noisy, failed = result.candidates
    assert noisy.information_bits == pytest.approx(
        1 + 0.9 * log2(0.9) + 0.1 * log2(0.1)
    )
    assert failed.information_bits == 0.5
    assert failed.outcomes[-1].posterior == (0.5, 0.5)


@pytest.mark.parametrize("prior", [(0.13, 0.87), (0.7, 0.3), (1, 0)])
def test_identical_likelihoods_never_gain_information_from_roundoff(prior):
    result = run(measurement("same", ((0.17, 0.83), (0.17, 0.83))), prior=prior)
    assert result.candidates[0].information_bits == 0
    assert result.selected_measurement_id is None


def test_budget_and_zero_information_do_not_force_an_experiment():
    assert run(measurement("expensive", cost=1.01)).selected_measurement_id is None
    assert (
        run(measurement("free", ((1, 0), (1, 0)), cost=0)).selected_measurement_id
        is None
    )
    assert run().selected_measurement_id is None
    assert (
        run(measurement("decimal", cost=0.3), budget=0.3).selected_measurement_id
        == "decimal"
    )


def test_impossible_outcome_and_zero_prior_keep_their_meaning():
    result = run(
        measurement("test", ((1, 0, 0), (0, 1, 0)), outcomes=("a", "b", "outside")),
        prior=(1, 0),
    )
    assert result.prior_entropy_bits == 0
    assert result.selected_measurement_id is None
    assert result.candidates[0].outcomes[1].posterior is None
    assert result.candidates[0].outcomes[2].posterior is None


def test_ties_use_cost_and_identity_without_input_order_dependence():
    candidates = (
        measurement("z", cost=0.5),
        measurement("a", cost=0.5),
        measurement("costly"),
    )
    assert run(*candidates).selected_measurement_id == "a"
    assert run(*reversed(candidates)).selected_measurement_id == "a"
    assert (
        run(*candidates).candidates[0].information_bits
        == run(*candidates).candidates[1].information_bits
    )


def test_unbalanced_prior_changes_information_and_ordering():
    result = run(measurement("resolve"), prior=(0.9, 0.1))
    assert result.prior_entropy_bits == pytest.approx(
        -0.9 * log2(0.9) - 0.1 * log2(0.1)
    )
    assert result.candidates[0].information_bits == result.prior_entropy_bits
    assert tuple(row.probability for row in result.candidates[0].outcomes) == (0.9, 0.1)


@pytest.mark.parametrize(
    "rows",
    [
        ((0.6, 0.3), (0.2, 0.8)),
        ((True, 0), (0, 1)),
        ((float("nan"), 0), (0, 1)),
        ((-0.1, 1.1), (0, 1)),
    ],
)
def test_rejects_uninterpretable_likelihoods(rows):
    with pytest.raises(ValueError):
        measurement("bad", rows)


def test_rejects_missing_hypotheses_and_mismatched_cost_scales():
    complete = measurement("test")
    with pytest.raises(ValueError, match="exactly"):
        run(replace(complete, likelihoods=complete.likelihoods[:1]))
    with pytest.raises(ValueError, match="cost unit"):
        run(replace(complete, cost_unit="hours"))
    with pytest.raises(ValueError, match="sum to one"):
        run(complete, prior=(0.3, 0.3))
    with pytest.raises(ValueError, match="unique"):
        run(complete, complete)


def test_method_credit_is_recorded_and_reused_without_claiming_data():
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("information planning"), allo.attribution():
        first = run(measurement("test"))
        second = run(measurement("test"))
        evidence = allo.assemble_target_evidence("target", observations=(), sources=())
    for result in (first, second):
        assert result.attribution["status"] == "recorded"
        assert {row["id"] for row in result.attribution["references"]} == {
            "doi:10.1214/aoms/1177728069"
        }
        assert {tuple(row["roles"]) for row in result.attribution["uses"]} == {
            ("scientific_criterion",)
        }
        assert "1177728069" in ackredit.Attribution.from_dict(
            result.attribution["ackredit"]
        ).report("bibtex")
    assert evidence.attribution["references"] == []
