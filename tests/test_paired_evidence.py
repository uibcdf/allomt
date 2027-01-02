"""Independent controls for AlloMT #98 paired measurements and constraints."""

from dataclasses import replace
from pathlib import Path

import pytest
from test_nmr_model_discrimination import nmr_context, profile

import allomt as allo


def compression_case():
    x, y = (1, -1, 0, 0), (0, 0, 1, -1)
    rows = (
        profile(1, tuple((h, 0) for h in x)),
        profile(2, tuple((b, 5 * (a - b)) for a, b in zip(x, y, strict=True))),
        profile(3, tuple((h, 5 * h) for h in x)),
        profile(4, tuple((h, 10 * h) for h in x)),
        profile(5, (None, (1, 1), (2, 2), (3, 3))),
    )
    return allo.compare_chesca_nuclear_clusters(
        nmr_context(), conditions=("a", "b", "c", "d"), profiles=rows
    )


def test_combined_shift_alias_does_not_establish_two_nuclear_support():
    result = compression_case()
    pair = result.pairs[0]
    assert pair.proton_correlation == pytest.approx(0)
    assert pair.nitrogen_correlation is None
    assert pair.combined_correlation == pytest.approx(1)
    assert pair.combined_co_clustered and not pair.proton_co_clustered
    assert pair.nitrogen_co_clustered is None
    assert result.unassigned == (result.profiles[-1].residue,)
    assert result.shared_clusters == (
        (result.profiles[2].residue, result.profiles[3].residue),
    )


def designs(widths=(2, 2)):
    return tuple(
        allo.CategoricalMeasurementDesign(
            f"M{i}", f"reporter {i}", tuple(str(j) for j in range(width)), 1
        )
        for i, width in enumerate(widths)
    )


def jointly(rows, *, widths=(2, 2), mass=0, budget=1000):
    return allo.calibrate_joint_measurements(
        designs=designs(widths),
        hypotheses=("X", "Y"),
        blocks=rows,
        cost_unit="slots",
        total_pseudocount=mass,
        assumptions="different experimental dates, known classes",
        max_pair_cells=budget,
    )


def xor_blocks():
    return tuple(
        allo.JointCalibrationBlock(str(i), label, outcomes, "analytic calibration")
        for label, observations in (
            ("X", (("0", "0"), ("1", "1"))),
            ("Y", (("0", "1"), ("1", "0"))),
        )
        for i, outcomes in enumerate(observations)
    )


def test_calibrated_joint_likelihood_recovers_information_in_matched_pairs():
    fit = jointly(xor_blocks())
    assert fit.pairs[0].likelihood.likelihoods[0].probabilities == (0.5, 0, 0, 0.5)
    assert fit.pairs[0].independent_baselines[0].probabilities == (0.25,) * 4
    question = allo.AllostericMechanismQuestion(
        "test", "declared", "probe", "reporter", "shared"
    )
    base = allo.plan_mechanism_measurement(
        question,
        hypotheses=tuple(
            allo.AllostericHypothesis(h, h, 0.5, "declared") for h in ("X", "Y")
        ),
        measurements=fit.measurements,
        budget=2,
        cost_unit="slots",
    )
    plan = allo.plan_two_step_mechanism_measurements(
        base,
        joint_likelihoods=(fit.pairs[0].likelihood,),
        assumptions="same complete matched observations",
    )
    assert base.selected_measurement_id is None
    assert plan.selected_first == "M0"
    first = allo.MechanismObservation(question, "M0", "0", "heldout first")
    second = allo.MechanismObservation(question, "M1", "0", "heldout second")
    updated = allo.update_two_step_mechanism_hypotheses(plan, first, second)
    assert [h.prior_probability for h in updated.hypotheses] == [1.0, 0.0]


def test_equal_total_prior_mass_matches_marginals_across_unequal_axes():
    rows = tuple(replace(b, outcomes=(*b.outcomes, "0")) for b in xor_blocks())
    fit = jointly(rows, widths=(2, 3, 2), mass=6)
    assert len(fit.pairs) == 3
    assert fit.pairs[0].forecasts[0].pseudocount == 1
    assert fit.pairs[1].forecasts[0].pseudocount == 1.5
    assert fit.measurements[1].likelihoods[0].probabilities == pytest.approx(
        (3 / 8, 3 / 8, 2 / 8)
    )
    for pair in fit.pairs:
        m1, m2 = (
            next(m for m in fit.measurements if m.measurement_id == key)
            for key in (pair.likelihood.first, pair.likelihood.second)
        )
        for i, row in enumerate(pair.independent_baselines):
            assert row.probabilities == pytest.approx(
                tuple(
                    a * b
                    for a in m1.likelihoods[i].probabilities
                    for b in m2.likelihoods[i].probabilities
                )
            )


def test_missing_axis_duplicate_and_unobserved_class_are_rejected():
    rows = xor_blocks()
    with pytest.raises(ValueError, match="unique within"):
        jointly((*rows, rows[0]))
    with pytest.raises(ValueError, match="cover"):
        jointly((*rows[1:], replace(rows[0], outcomes=("0",))))
    with pytest.raises(ValueError, match="at least one"):
        jointly(rows[:2])
    with pytest.raises(ValueError, match="work budget"):
        jointly(rows, budget=7)


def test_category_coverage_distinguishes_unobserved_from_zero_support():
    cached = jointly(xor_blocks()).pairs[0]
    scored = allo.assess_categorical_forecasts(
        cached.forecasts[0],
        observations=(allo.CategoricalObservation("future", "1", "analytic"),),
        baseline=cached.independent_baselines[0].probabilities,
        baseline_context="product",
        transfer_assumptions="heldout",
    )
    c0, c1, c2, _ = allo.summarize_categorical_outcome_coverage(scored)
    assert c0.calibration_blocks == 1 and c0.evaluated_blocks == 0
    assert c0.mean_forecast_log_bits is None and c0.forecast_zero_support == ()
    assert c1.calibration_blocks == 0 and c1.evaluated_blocks == 1
    assert c1.mean_forecast_log_bits is None and c1.forecast_zero_support == ("future",)
    assert c1.mean_baseline_log_bits == 2
    assert c2.evaluated_blocks == 0


def test_shared_calibration_can_fail_despite_each_contrast_fitting(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    from check_shared_assembly_calibration import run

    rows = run()
    yes, no = rows["shared_difference"], rows["inconsistent_differences"]
    assert yes["feasible_difference"] == (4, 4)
    assert no["status"] == "incompatible"
    assert no["feasible_difference"] is None
    assert [x["bounded_status"] for x in no["contrasts"]] == [
        "compatible",
        "compatible",
    ]
    assert no["constraints"][1]["difference_bounds"] == (1.5, 2.5)
    assert (
        rows["no_redistribution_contradiction"]["constraints"][1]["status"]
        == "unchanged_fraction_contradiction"
    )


def test_shared_calibration_requires_an_exact_common_activity_anchor():
    context = allo.AssemblyFunctionalContext(
        "P", "matched", "rate", "1/s", "particle_fraction", "per particle"
    )

    def assembly(exposure, p):
        return allo.bound_assembly_activity(
            context,
            exposures=(exposure,),
            assumptions="two states",
            states=tuple(
                allo.AssemblyActivityBounds(
                    allo.AssemblyState(str(i + 1), (("P", i + 1),)),
                    (f, f),
                    (0, 10),
                    "declared",
                )
                for i, f in enumerate((1 - p, p))
            ),
        )

    ref = assembly("base", 0.5)
    readout = allo.FunctionalReadout(5, "1/s", "shared uncertain baseline", (4.5, 5.5))
    comparisons = []
    for exposure, fraction in (("a", 0.25), ("b", 0.75)):
        treated = assembly(exposure, fraction)
        bounds = allo.bound_assembly_activity_contrast(
            ref, treated, assumptions="fixed per-state activity"
        )
        obs = allo.AssemblyFunctionalContrast(
            context, ref.exposures, treated.exposures, readout, readout
        )
        comparisons.append(
            allo.check_assembly_activity_contrast(bounds, obs, tolerance=0)
        )
    assert allo.check_shared_two_state_calibration(comparisons).status == "unresolved"


def test_ackredit_for_nuclear_and_calibrated_branches():
    ackredit = pytest.importorskip("ackredit")
    from allomt._references import (
        CATEGORICAL_PREDICTIVE,
        CHESCA,
        CHESCA_COMPLETE_LINKAGE,
    )

    with ackredit.session("nuclear and paired calibration"), allo.attribution():
        nmr = compression_case()
        zero = jointly(xor_blocks())
        positive = jointly(xor_blocks(), mass=4)
        bib = ackredit.get_attribution().report("bibtex").lower()
    assert nmr.attribution["references"][0]["id"] == CHESCA_COMPLETE_LINKAGE["id"]
    assert zero.pairs[0].forecasts[0].attribution["references"] == []
    assert (
        positive.pairs[0].forecasts[0].attribution["references"][0]["id"]
        == CATEGORICAL_PREDICTIVE["id"]
    )
    assert CHESCA["doi"].lower() not in bib
    assert all(
        r["doi"].lower() in bib
        for r in (CHESCA_COMPLETE_LINKAGE, CATEGORICAL_PREDICTIVE)
    )
