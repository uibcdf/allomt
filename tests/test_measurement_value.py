"""Numerical and scientific provenance controls for AlloMT #99."""

from dataclasses import replace
from pathlib import Path

import pytest
from test_nmr_model_discrimination import nmr_context, profile
from test_paired_evidence import jointly, xor_blocks

import allomt as allo


def _xor_plan(fit):
    return allo.plan_mechanism_measurement(
        allo.AllostericMechanismQuestion(
            "analytic", "matched", "probe", "reporter", "same batch"
        ),
        hypotheses=tuple(
            allo.AllostericHypothesis(h, h, 0.5, "known class") for h in fit.hypotheses
        ),
        measurements=fit.measurements,
        budget=2,
        cost_unit="slots",
    )


def test_second_information_threshold_withholds_a_tentative_branch():
    fit = jointly(xor_blocks())
    plan = _xor_plan(fit)
    models = tuple(p.likelihood for p in fit.pairs)
    normal = allo.plan_two_step_mechanism_measurements(
        plan, joint_likelihoods=models, assumptions="perfect two-readout XOR"
    )
    threshold = allo.plan_two_step_mechanism_measurements(
        plan,
        joint_likelihoods=models,
        assumptions="strict gain threshold",
        minimum_second_information_bits=1,
    )
    assert normal.selected_first == "M0"
    assert normal.candidates[0].information_bits == 1
    assert threshold.selected_first is None
    assert threshold.minimum_second_information_bits == 1
    assert all(b.selected_second is None for b in threshold.candidates[0].branches)
    assert all(
        b.candidates[0].information_bits == 1 for b in threshold.candidates[0].branches
    )
    with pytest.raises(ValueError, match="nonnegative"):
        allo.plan_two_step_mechanism_measurements(
            plan,
            joint_likelihoods=models,
            assumptions="invalid",
            minimum_second_information_bits=-1,
        )


def test_blending_preserves_both_marginals_and_declared_endpoints():
    fit = jointly(xor_blocks())
    independent = allo.blend_joint_measurement_likelihoods(fit, dependence_weight=0)
    mixed = allo.blend_joint_measurement_likelihoods(fit, dependence_weight=0.5)
    joint = allo.blend_joint_measurement_likelihoods(fit, dependence_weight=1)
    assert independent[0].likelihoods == fit.pairs[0].independent_baselines
    assert joint[0] == fit.pairs[0].likelihood
    assert mixed[0].likelihoods[0].probabilities == (0.375, 0.125, 0.125, 0.375)
    assert mixed[0].likelihoods[1].probabilities == (0.125, 0.375, 0.375, 0.125)
    result = allo.plan_two_step_mechanism_measurements(
        _xor_plan(fit),
        joint_likelihoods=mixed,
        assumptions="positive middle dependence",
    )
    assert result.selected_first == "M0"
    assert 0 < result.candidates[0].information_bits < 1
    with pytest.raises(ValueError, match="between"):
        allo.blend_joint_measurement_likelihoods(fit, dependence_weight=1.01)


def test_paired_loss_bootstraps_physical_blocks_without_double_counting():
    rows = (
        allo.PairedLossBlock("date-a", 2.0, 1.0, "paired readings averaged"),
        allo.PairedLossBlock("date-b", 1.0, 2.0, "paired readings averaged"),
    )
    kwargs = dict(endpoint="loss", unit="bit", independence="separate dates")
    result = allo.assess_paired_block_loss_gain(rows, **kwargs)
    assert result.gains == (1, -1) and result.mean_gain == 0
    assert result.draws == 4 and result.resampling == "exact"
    assert result.interval == pytest.approx((-0.925, 0.925))
    assert allo.assess_paired_block_loss_gain(rows[:1], **kwargs).interval is None
    with pytest.raises(ValueError, match="unique"):
        allo.assess_paired_block_loss_gain((*rows, rows[0]), **kwargs)
    with pytest.raises(ValueError, match="finite"):
        allo.PairedLossBlock("unsupported", 0, float("inf"), "declared")


def _reference_nuclear():
    return allo.compare_chesca_nuclear_clusters(
        nmr_context(),
        conditions=("a", "b", "c", "d"),
        profiles=(
            profile(1, ((1, 1), (-1, -1), (0, 0), (0, 0))),
            profile(2, ((1, 1), (-1, -1), (0.3, 0.3), (-0.3, -0.3))),
            profile(3, ((1, 0), (-1, 0), (0, 0), (0, 0))),
        ),
    )


def test_nuclear_thresholds_recut_fixed_axes_and_report_unresolved_channels():
    ref = _reference_nuclear()
    result = allo.assess_chesca_nuclear_thresholds(ref, cutoffs=(0.90, 0.95, 0.98))
    first, middle, high = result.scenarios
    assert first.jointly_evaluable_pairs == 1
    assert len(first.nuclear_pairs) == len(middle.nuclear_pairs) == 1
    assert high.nuclear_pairs == result.persistent_nuclear_pairs == ()
    assert all(
        s.cuts[1].unresolved == (ref.profiles[2].residue,) for s in result.scenarios
    )
    assert middle.cuts == ref.cuts
    with pytest.raises(ValueError, match="distinct"):
        allo.assess_chesca_nuclear_thresholds(ref, cutoffs=(0.95, 0.95))


def _assembly_data():
    from check_absolute_assembly_activity import observations

    return observations()


def test_bounded_assembly_fit_uses_both_fraction_axes_and_activity_order(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    data = _assembly_data()
    fitted = allo.fit_bounded_two_state_activities(data["bounded_compatible"])
    assert fitted.status == "compatible"
    assert fitted.ranges == ((1.875, 3.75), (6.25, 8.125))
    assert [r.ordering for r in fitted.regions] == ["state_1_le_state_2"]
    assert (
        allo.fit_bounded_two_state_activities(
            data["normalization_restricts_fraction"]
        ).status
        == "incompatible"
    )
    assert (
        allo.fit_bounded_two_state_activities(
            data["missing_absolute_observation"]
        ).status
        == "incomplete"
    )
    with pytest.raises(ValueError, match="work budget"):
        allo.fit_bounded_two_state_activities(
            data["bounded_compatible"], max_exposures=2
        )


def test_degenerate_absolute_activity_region_retains_exact_point(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    seed = _assembly_data()["bounded_compatible"][:2]
    rows = []
    for source, fractions, value in zip(seed, ((1, 0), (0, 1)), (7, 2), strict=True):
        comp = source.composition
        states = tuple(
            replace(s, fraction_bounds=(x, x))
            for s, x in zip(comp.states, fractions, strict=True)
        )
        model = allo.bound_assembly_activity(
            comp.context,
            exposures=comp.exposures,
            states=states,
            assumptions=comp.assumptions,
        )
        rows.append(
            allo.AssemblyActivityObservation(
                model,
                allo.FunctionalReadout(
                    value, "1/s", "exact analytical readout", (value, value)
                ),
            )
        )
    result = allo.fit_bounded_two_state_activities(rows)
    assert result.ranges == ((7, 7), (2, 2))
    assert result.regions[0].ordering == "state_1_ge_state_2"
    assert result.regions[0].vertices == ((7, 2),)


def test_credit_follows_clustering_and_paired_resampling(monkeypatch):
    ackredit = pytest.importorskip("ackredit")
    from allomt._references import BOOTSTRAP, CHESCA_COMPLETE_LINKAGE

    ref = _reference_nuclear()
    with ackredit.session("threshold replay"), allo.attribution():
        clustered = allo.assess_chesca_nuclear_thresholds(ref, cutoffs=(0.9, 0.98))
        report = ackredit.get_attribution().report("bibtex").lower()
    assert {r["id"] for r in clustered.attribution["references"]} == {
        CHESCA_COMPLETE_LINKAGE["id"]
    }
    assert BOOTSTRAP["doi"].lower() not in report

    rows = (
        allo.PairedLossBlock("A", 1, 2, "analytic"),
        allo.PairedLossBlock("B", 2, 1, "analytic"),
    )
    with ackredit.session("date bootstrap"), allo.attribution():
        kwargs = dict(
            endpoint="paired losses", unit="bit", independence="separate dates"
        )
        single = allo.assess_paired_block_loss_gain(rows[:1], **kwargs)
        paired = allo.assess_paired_block_loss_gain(rows, **kwargs)
        report = ackredit.get_attribution().report("bibtex").lower()
    assert single.attribution["references"] == []
    assert {r["id"] for r in paired.attribution["references"]} == {BOOTSTRAP["id"]}
    assert BOOTSTRAP["doi"].lower() in report
    assert CHESCA_COMPLETE_LINKAGE["doi"].lower() not in report
