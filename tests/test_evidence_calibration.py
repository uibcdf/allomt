"""Numerical controls and execution-credit guards for AlloMT #97."""

import json
from dataclasses import replace
from math import cos, radians, sin
from pathlib import Path

import pytest
from test_nmr_model_discrimination import nmr_context, profile

import allomt as allo


def panel(rows, cutoff=0.98):
    return allo.analyze_chesca_correlations(
        nmr_context(),
        conditions=("a", "b", "c", "d"),
        profiles=rows,
        absolute_correlation_cutoff=cutoff,
    )


def chain_panel():
    rows = []
    for i, degrees in enumerate((0, 8, 19), 1):
        angle = radians(degrees)
        values = (cos(angle), -cos(angle), sin(angle), -sin(angle))
        rows.append(profile(i, tuple((x, 0) for x in values)))
    return tuple(rows)


def test_complete_linkage_rejects_transitive_chaining_and_preserves_identity():
    rows = chain_panel()
    original = panel(rows)
    assert len(original.clusters) == 1
    complete = allo.cluster_chesca_complete_linkage(original)
    assert complete.clusters == ((rows[0].residue, rows[1].residue), (rows[2].residue,))
    assert (
        allo.cluster_chesca_complete_linkage(panel(rows[::-1])).clusters
        == complete.clusters
    )


def test_complete_linkage_updates_to_the_minimum_of_every_cross_pair():
    # Two cliques share strong bridge edges but the weakest cross-edge fails.
    rows = chain_panel()
    both = (*rows, replace(rows[-1], residue=allo.ResidueIdentity("A", "4", "ALA")))
    result = allo.cluster_chesca_complete_linkage(panel(both))
    assert result.clusters == tuple(
        tuple(r.residue for r in group) for group in (both[:2], both[2:])
    )


def test_condition_deletion_withholds_unresolved_and_preserves_fixed_axis():
    rows = (
        profile(1, ((0, 0), (0, 0), (0, 0), (1, 0))),
        profile(2, ((0, 0), (0, 0), (0, 0), (2, 0))),
        profile(3, ((0, 0), (1, 0), (2, 0), None)),
    )
    full = allo.cluster_chesca_complete_linkage(panel(rows))
    result = allo.assess_chesca_cluster_sensitivity(full)
    assert len(result.pairs) == 1
    assert result.pairs[0].evaluable == result.pairs[0].co_clustered == 3
    assert result.deletions[-1].unresolved == (rows[0].residue, rows[1].residue)
    assert result.deletions[-1].clusters == ()


def observations(labels, prefix):
    return tuple(
        allo.CategoricalObservation(f"{prefix}-{i}", label, "analytical block")
        for i, label in enumerate(labels)
    )


def calibrate(pseudocount=1):
    return allo.calibrate_categorical_outcomes(
        endpoint="paired functional readout category",
        outcomes=("low", "medium", "high"),
        calibration=observations(("low", "low", "high"), "train"),
        pseudocount=pseudocount,
        exchangeability="independent complete controls",
    )


def score(forecast, outcomes, baseline=(0.25, 0.25, 0.5), prefix="held"):
    return allo.assess_categorical_forecasts(
        forecast,
        observations=observations(outcomes, prefix),
        baseline=baseline,
        baseline_context="declared before evaluation",
        transfer_assumptions="new experimental blocks",
    )


def test_smoothed_multiclass_scores_and_held_out_split():
    forecast = calibrate()
    assert forecast.counts == (2, 0, 1)
    assert forecast.probabilities == pytest.approx((0.5, 1 / 6, 1 / 3))
    result = score(forecast, ("low",))
    assert result.mean_forecast_log_bits == 1
    assert result.mean_baseline_log_bits == 2
    assert result.log_comparison == "forecast_lower"
    assert result.mean_forecast_brier == pytest.approx(7 / 18)
    with pytest.raises(ValueError, match="disjoint"):
        score(forecast, ("low",), prefix="train")
    with pytest.raises(ValueError, match="declared outcomes"):
        score(forecast, ("unknown",))


@pytest.mark.parametrize(
    "baseline,comparison",
    [((0.25, 0.25, 0.5), "baseline_lower"), ((1, 0, 0), "both_infinite")],
)
def test_log_loss_preserves_exact_zero_support(baseline, comparison):
    result = score(calibrate(0), ("medium",), baseline)
    assert result.mean_forecast_log_bits is None
    assert result.forecast_zero_support == ("held-0",)
    assert result.log_comparison == comparison
    # Extended-real losses are encoded with explicit support flags and JSON null.
    json.dumps(result.mean_forecast_log_bits, allow_nan=False)


def test_assembly_interval_overlap_and_mismatched_pool(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    from check_assembly_redistribution import run

    result = run()
    assert result["model_bounds"] == (-1.75, -0.5)
    cases = result["cases"]
    assert cases["overlap"]["bounded_status"] == "compatible"
    assert cases["outside"]["bounded_status"] == "incompatible"
    assert cases["outside"]["interval_gap"] == pytest.approx(0.4)
    assert cases["point_outside_interval_overlaps"]["point_status"] == "incompatible"
    assert cases["point_outside_interval_overlaps"]["bounded_status"] == "compatible"
    assert cases["different_normalization"]["match"]["mismatches"] == ("normalization",)
    assert cases["different_normalization"]["interval_gap"] is None


def test_pka_correspondence_requires_all_conditions_and_both_representations(
    monkeypatch,
):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    from compare_pka_cluster_stability import concordant_core

    a, b = allo.AmideShift(8, 122), allo.AmideShift(9, 122)
    wt = ({(20, "A"): a, (21, "G"): a, (22, "S"): b},) * 4
    short = ({(20, "A"): b, (21, "G"): a, (22, "S"): b},) * 4
    full_row = {(75, "A"): b, (76, "G"): a, (77, "S"): b}
    full = (full_row, full_row, {**full_row, (76, "G"): b, (77, "T"): a}, full_row)
    core, excluded = concordant_core(wt, short, full)
    assert [row[0].residue_id for row in core] == ["20"]
    assert excluded == [(21, "inconsistent_jc_shifts"), (22, "conflicting_assignment")]


def test_real_credit_tracks_only_executed_methods():
    ackredit = pytest.importorskip("ackredit")
    from allomt._references import (
        BRIER,
        CATEGORICAL_PREDICTIVE,
        CHESCA,
        CHESCA_COMPLETE_LINKAGE,
        LOGARITHMIC_SCORE,
    )

    corr = panel(chain_panel())
    calibrated = calibrate()
    cases = (
        (
            lambda: allo.cluster_chesca_complete_linkage(corr),
            (CHESCA_COMPLETE_LINKAGE,),
        ),
        (calibrate, (CATEGORICAL_PREDICTIVE,)),
        (lambda: calibrate(0), ()),
        (lambda: score(calibrated, ("low",)), (BRIER, LOGARITHMIC_SCORE)),
    )
    for operation, expected in cases:
        with ackredit.session("R20 branch credit"), allo.attribution():
            one, two = operation(), operation()
            bibtex = ackredit.get_attribution().report("bibtex").lower()
        for result in (one, two):
            assert {r["id"] for r in result.attribution["references"]} == {
                r["id"] for r in expected
            }
        for item in (
            CHESCA,
            CHESCA_COMPLETE_LINKAGE,
            BRIER,
            CATEGORICAL_PREDICTIVE,
            LOGARITHMIC_SCORE,
        ):
            assert (item["doi"].lower() in bibtex) == (item in expected)
