"""Independent controls and explicit receiving gaps for AlloMT #95."""

from dataclasses import replace
from itertools import product
from math import cos, fsum, sin

import pytest

import allomt as allo


def nmr_context():
    return allo.NMRShiftContext(
        "analytic",
        "WT",
        "matched ppm",
        "assigned amides; fast exchange tested separately",
    )


def profile(number, values):
    return allo.NMRShiftProfile(
        allo.ResidueIdentity("A", str(number), "ALA"),
        tuple(None if v is None else allo.AmideShift(*v) for v in values),
        "analytic input",
    )


def project(profiles):
    return allo.analyze_chespa(
        nmr_context(),
        reference="apo",
        activated="holo",
        perturbed="mutant",
        profiles=profiles,
    )


def test_chespa_signed_projection_off_axis_and_unresolved_assignments():
    result = project(
        (
            profile(1, ((8, 100), (9, 105), (8.5, 102.5))),
            profile(2, ((0, 0), (1, 0), (-2, 5))),
            profile(3, ((0, 0), (0, 0), (1, 1))),
            profile(4, ((0, 0), (1, 0), (0, 0))),
            profile(5, (None, (1, 0), (1, 0))),
        )
    )
    a, b, c, d, e = result.projections
    assert a.fractional_shift == pytest.approx(0.5) and a.cosine == pytest.approx(1)
    assert a.orthogonal_shift == pytest.approx(0)
    assert b.fractional_shift == -2 and b.orthogonal_shift == 1
    assert b.cosine == pytest.approx(-2 / (5**0.5))
    assert c.status == "unresolved_reference" and c.fractional_shift is None
    assert d.fractional_shift == 0 and d.cosine is None
    assert e.status == "missing_assignment"
    assert (
        project((profile(1, ((0, 0), (1, 0), (2, 0))),)).projections[0].fractional_shift
        == 2
    )
    with pytest.raises(ValueError, match="unique"):
        project((result.profiles[0], result.profiles[0]))


def correlate(profiles, conditions=("apo", "agonist", "antagonist", "analogue")):
    return allo.analyze_chesca_correlations(
        nmr_context(), conditions=conditions, profiles=profiles
    )


def test_chesca_signed_clusters_missing_constant_and_leave_one_out():
    rows = (
        profile(1, tuple((v, 0) for v in (0, 1, 2, 3))),
        profile(2, tuple((-v, 0) for v in (0, 1, 2, 3))),
        profile(3, ((1, 0),) * 4),
        profile(4, ((1, 0), None, (2, 0), (3, 0))),
        profile(5, tuple((v, 0) for v in (0, 0, 0, 100))),
    )
    result = correlate(rows)
    assert result.pairs[0].correlation == pytest.approx(-1)
    assert result.pairs[0].linked
    assert result.clusters[0] == (rows[0].residue, rows[1].residue)
    assert [s for _, s in result.excluded] == [
        "unresolved_variation",
        "missing_assignment",
    ]
    influential = next(p for p in result.pairs if p.second == rows[4].residue)
    assert influential.leave_one_out[-1] == ("analogue", None)
    # Combined shifts must be signed H+0.2N, not a displacement norm.
    cancelled = profile(6, tuple((v, -5 * v) for v in range(4)))
    assert correlate((cancelled,)).excluded[0][1] == "unresolved_variation"
    with pytest.raises(ValueError, match="panel"):
        correlate((replace(rows[0], shifts=rows[0].shifts[:-1]),))
    with pytest.raises(ValueError, match="three"):
        correlate((profile(1, ((1, 1), (2, 2))),), conditions=("a", "b"))


def population_prediction():
    return allo.predict_substituent_population_linkage(
        allo.BindingCycleContext(
            "model", "matched", allo.ThermodynamicQuantity(300, "K"), "1 M"
        ),
        scaffold="S",
        first_substitution="A",
        second_substitution="B",
        states=(
            allo.SubstituentPopulationState("one", "one", 0.5, 0.75, 0.75, "analytic"),
            allo.SubstituentPopulationState("two", "two", 0.5, 0.25, 0.25, "analytic"),
        ),
        assumptions="exhaustive common states; additive within states",
    )


def test_state_nonadditivity_reconstructs_observation_without_changing_forecast():
    prediction = population_prediction()
    result = allo.decompose_substituent_nonadditivity(
        prediction,
        observed_nonadditivity=2.5,
        observed_double=(("one", 0.5), ("two", 0.5)),
        provenance="fourth ligand; same context",
    )
    assert sum(
        s.transition_weight * s.state_nonadditivity for s in result.states
    ) == pytest.approx(2.5)
    assert [s.state_nonadditivity for s in result.states] == pytest.approx([10 / 9, 10])
    changed = allo.decompose_substituent_nonadditivity(
        prediction,
        observed_nonadditivity=2.5,
        observed_double=(("one", 0.9), ("two", 0.1)),
        provenance="changed observation",
    )
    assert [s.state_nonadditivity for s in changed.states] == pytest.approx([2, 2])
    assert prediction.nonadditivity_ratio == 1.25
    with pytest.raises(ValueError, match="identities"):
        allo.decompose_substituent_nonadditivity(
            prediction,
            observed_nonadditivity=1,
            observed_double=(("two", 0.5), ("one", 0.5)),
            provenance="wrong order",
        )
    zero = replace(
        prediction,
        states=(
            replace(prediction.states[0], first_bound=0),
            replace(prediction.states[1], first_bound=1),
        ),
    )
    unsupported = allo.decompose_substituent_nonadditivity(
        zero,
        observed_nonadditivity=1,
        observed_double=(("one", 0.5), ("two", 0.5)),
        provenance="observed unsupported state",
    )
    assert unsupported.status == "unsupported_observation"
    assert unsupported.states[0].state_nonadditivity is None


def cycle(block_id, offset=0, interaction=2, missing=False):
    a = allo.ResidueSubstitution(allo.ResidueIdentity("A", "1", "A"), "V")
    b = allo.ResidueSubstitution(allo.ResidueIdentity("A", "2", "G"), "S")
    variants = []
    for name, substitutions, value in (
        ("WT", (), 1),
        ("a", (a,), 2),
        ("b", (b,), 4),
        ("ab", (a, b), 5 + interaction),
    ):
        readout = (
            None
            if missing and name == "ab"
            else allo.FunctionalReadout(value + offset, "fitness", block_id)
        )
        modulation = allo.assess_functional_modulation(
            allo.FunctionalAssay(
                name, "binding fitness", "ligand", "exposure", "matched", "fitness"
            ),
            basal=None,
            probe_only=readout,
            intervention_only=None,
            combined=None,
            neutral_margin=0,
        )
        variants.append(allo.FunctionalVariant("WT", modulation, substitutions))
    return allo.MutationCycleBlock(
        block_id, *variants, "four arms from the same independent experiment"
    )


def test_paired_epistasis_cancels_shared_offsets_and_preserves_missing_blocks():
    blocks = (cycle("a", offset=100), cycle("b", offset=-100), cycle("c", offset=1000))
    result = allo.assess_replicate_epistasis(
        blocks,
        response="probe_only",
        independence="independent experiments, no shared controls",
        neutral_margin=0.1,
    )
    assert result.block_epistasis == (2, 2, 2) and result.percentile_interval == (2, 2)
    assert result.draws == 27 and result.direction == "positive"
    missing = allo.assess_replicate_epistasis(
        (blocks[0], cycle("missing", missing=True)),
        response="probe_only",
        independence="separate controls",
        neutral_margin=0,
    )
    assert missing.status == "missing_conditions" and missing.mean_epistasis is None
    one = allo.assess_replicate_epistasis(
        blocks[:1], response="probe_only", independence="one", neutral_margin=0
    )
    assert one.percentile_interval is None
    with pytest.raises(ValueError, match="unique"):
        allo.assess_replicate_epistasis(
            (blocks[0], blocks[0]),
            response="probe_only",
            independence="invalid",
            neutral_margin=0,
        )


def xor_plan(budget=2):
    question = allo.AllostericMechanismQuestion("analytic", "WT", "M", "R", "matched")
    hypotheses = tuple(
        allo.AllostericHypothesis(h, h, 0.5, "declared")
        for h in ("concerted", "decoupled")
    )
    measurements = tuple(
        allo.MechanismMeasurement(
            name,
            "reporter " + name,
            ("low", "high"),
            tuple(
                allo.MeasurementLikelihood(h.hypothesis_id, (0.5, 0.5))
                for h in hypotheses
            ),
            1,
            "slots",
            "frozen",
        )
        for name in ("A", "B")
    )
    plan = allo.plan_mechanism_measurement(
        question,
        hypotheses=hypotheses,
        measurements=measurements,
        budget=budget,
        cost_unit="slots",
    )
    joint = allo.JointMeasurementLikelihood(
        "A",
        "B",
        (
            allo.MeasurementLikelihood("concerted", (0.5, 0, 0, 0.5)),
            allo.MeasurementLikelihood("decoupled", (0, 0.5, 0.5, 0)),
        ),
        "joint reporter dependence",
    )
    return plan, joint


def test_two_step_dependence_reveals_information_in_a_greedy_blind_spot():
    plan, joint = xor_plan()
    assert plan.selected_measurement_id is None
    result = allo.plan_two_step_mechanism_measurements(
        plan, joint_likelihoods=(joint,), assumptions="nondestructive matched reporters"
    )
    assert result.selected_first == "A"
    assert result.candidates[0].information_bits == pytest.approx(1)
    assert [b.selected_second for b in result.candidates[0].branches] == ["B", "B"]
    assert result.candidates[0].expected_cost == 2
    limited = allo.plan_two_step_mechanism_measurements(
        xor_plan(1)[0], joint_likelihoods=(joint,), assumptions="same joint model"
    )
    assert limited.selected_first is None
    independent = replace(
        joint,
        likelihoods=tuple(
            replace(r, probabilities=(0.25,) * 4) for r in joint.likelihoods
        ),
    )
    assert (
        allo.plan_two_step_mechanism_measurements(
            plan, joint_likelihoods=(independent,), assumptions="explicit independence"
        ).selected_first
        is None
    )
    wrong = replace(
        joint,
        likelihoods=tuple(
            replace(r, probabilities=(1, 0, 0, 0)) for r in joint.likelihoods
        ),
    )
    with pytest.raises(ValueError, match="marginals"):
        allo.plan_two_step_mechanism_measurements(
            plan, joint_likelihoods=(wrong,), assumptions="invalid"
        )
    with pytest.raises(ValueError, match="budget"):
        allo.plan_two_step_mechanism_measurements(
            plan, joint_likelihoods=(joint,), assumptions="bounded", max_joint_cells=7
        )


def test_brier_score_is_multiclass_quality_not_a_calibration_claim():
    plan, _ = xor_plan()
    observation = allo.MechanismObservation(
        plan.question, "A", "low", "independent held-out outcome"
    )
    block = allo.MechanismForecastBlock(
        "one", plan, observation, (1, 0), "both forecasts frozen"
    )
    result = allo.assess_mechanism_forecasts((block,), independence="one experiment")
    assert result.forecast_scores == (0.5,) and result.baseline_scores == (0,)
    assert result.mean_gain == -0.5
    m = plan.candidates[0].measurement
    wrong = replace(
        m, likelihoods=tuple(replace(r, probabilities=(0, 1)) for r in m.likelihoods)
    )
    confident = allo.plan_mechanism_measurement(
        plan.question,
        hypotheses=plan.hypotheses,
        measurements=(wrong,),
        budget=1,
        cost_unit="slots",
    )
    failed = allo.assess_mechanism_forecasts(
        (replace(block, plan=confident),), independence="one"
    )
    assert failed.forecast_scores == (2,) and failed.outside_model_support == ("one",)
    with pytest.raises(ValueError, match="question"):
        allo.assess_mechanism_forecasts(
            (
                replace(
                    block,
                    observation=replace(
                        observation, question=replace(plan.question, target="other")
                    ),
                ),
            ),
            independence="invalid",
        )


def assembly(fractions, activities, exposure):
    states = tuple(
        allo.AssemblyActivityBounds(
            allo.AssemblyState(str(i), (("P", i + 1),)), f, a, "declared"
        )
        for i, (f, a) in enumerate(zip(fractions, activities, strict=True))
    )
    return allo.bound_assembly_activity(
        allo.AssemblyFunctionalContext(
            "P", "matched", "rate", "1/s", "particle_fraction", "per particle"
        ),
        exposures=(exposure,),
        states=states,
        assumptions="exhaustive fractions, linear state activity",
    )


def test_shared_assembly_calibration_cancels_and_witnesses_attain_bounds():
    activities = ((1, 3), (5, 8))
    reference = assembly(((0.25, 0.25), (0.75, 0.75)), activities, "before")
    same = assembly(((0.25, 0.25), (0.75, 0.75)), activities, "after")
    zero = allo.bound_assembly_activity_contrast(
        reference, same, assumptions="invariant calibration"
    )
    assert zero.change_bounds == (0, 0)
    changed = assembly(((0.5, 0.5), (0.5, 0.5)), activities, "after")
    result = allo.bound_assembly_activity_contrast(
        reference, changed, assumptions="invariant calibration"
    )
    assert result.change_bounds == (-1.75, -0.5)
    for endpoint, witness in zip(
        result.change_bounds, (result.lower_witness, result.upper_witness), strict=True
    ):
        assert (
            fsum(
                (q - p) * a
                for p, q, a in zip(
                    witness.reference_fractions,
                    witness.intervention_fractions,
                    witness.activities,
                    strict=True,
                )
            )
            == endpoint
        )
    unknown = assembly(((0.5, 0.5), (0.5, 0.5)), (None, None), "before")
    assert allo.bound_assembly_activity_contrast(
        unknown, replace(unknown, exposures=("after",)), assumptions="same unknowns"
    ).change_bounds == (0, 0)
    assert (
        allo.bound_assembly_activity_contrast(
            reference, changed, assumptions="limited", max_activity_vertices=3
        ).status
        == "over_budget"
    )
    with pytest.raises(ValueError, match="calibration"):
        allo.bound_assembly_activity_contrast(
            reference,
            assembly(((0.5, 0.5), (0.5, 0.5)), ((2, 3), (5, 8)), "after"),
            assumptions="invalid",
        )


def test_assembly_joint_bounds_match_exhaustive_two_state_vertices():
    ref = assembly(((0.1, 0.8), (0.2, 0.9)), ((-2, 3), (1, 8)), "before")
    treated = assembly(((0.3, 0.7), (0.3, 0.7)), ((-2, 3), (1, 8)), "after")
    result = allo.bound_assembly_activity_contrast(
        ref, treated, assumptions="shared box calibration"
    )
    values = [
        (q - p) * a + ((1 - q) - (1 - p)) * b
        for p, q, a, b in product((0.1, 0.8), (0.3, 0.7), (-2, 3), (1, 8))
    ]
    assert result.change_bounds == pytest.approx((min(values), max(values)))


def test_chesca_single_linkage_can_connect_an_unlinked_endpoint_pair():
    rows = tuple(
        profile(
            i, tuple((v, 0) for v in (cos(angle), -cos(angle), sin(angle), -sin(angle)))
        )
        for i, angle in enumerate((0, 0.12, 0.24))
    )
    result = correlate(rows)
    assert [pair.linked for pair in result.pairs] == [True, False, True]
    assert len(result.clusters) == 1 and len(result.clusters[0]) == 3


def test_second_measurement_changes_with_the_first_observed_outcome():
    template, _ = xor_plan()
    hypotheses = tuple(
        allo.AllostericHypothesis(str(i), str(i), 0.25, "analytic four mechanisms")
        for i in range(4)
    )
    # A separates groups; B resolves only the first group, C only the second.
    observed = ((0, 0, 0), (0, 1, 0), (1, 0, 0), (1, 0, 1))
    measurements = tuple(
        allo.MechanismMeasurement(
            name,
            name,
            ("low", "high"),
            tuple(
                allo.MeasurementLikelihood(
                    str(h), tuple(float(k == observed[h][i]) for k in range(2))
                )
                for h in range(4)
            ),
            1,
            "slots",
            "declared",
        )
        for i, name in enumerate(("A", "B", "C"))
    )
    joint = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        joint.append(
            allo.JointMeasurementLikelihood(
                measurements[i].measurement_id,
                measurements[j].measurement_id,
                tuple(
                    allo.MeasurementLikelihood(
                        str(h),
                        tuple(
                            float((a, b) == (observed[h][i], observed[h][j]))
                            for a, b in product(range(2), repeat=2)
                        ),
                    )
                    for h in range(4)
                ),
                "same complete model",
            )
        )
    plan = allo.plan_mechanism_measurement(
        template.question,
        hypotheses=hypotheses,
        measurements=measurements,
        budget=2,
        cost_unit="slots",
    )
    result = allo.plan_two_step_mechanism_measurements(
        plan, joint_likelihoods=joint, assumptions="nondestructive reporters"
    )
    chosen = next(c for c in result.candidates if c.first == result.selected_first)
    assert chosen.first == "A" and chosen.information_bits == pytest.approx(2)
    assert [b.selected_second for b in chosen.branches] == ["B", "C"]


def test_epistasis_bootstrap_seed_and_incompatible_cycle_are_explicit():
    rows = tuple(cycle(str(i), interaction=i) for i in range(4))
    arguments = dict(
        response="probe_only",
        independence="independent complete cycles",
        neutral_margin=0,
        max_draws=50,
        seed=17,
    )
    one = allo.assess_replicate_epistasis(rows, **arguments)
    two = allo.assess_replicate_epistasis(rows, **arguments)
    assert one.percentile_interval == two.percentile_interval
    assert one.resampling == "monte_carlo" and one.draws == 50
    assert one.mean_epistasis == 1.5
    changed = replace(
        rows[-1],
        double=replace(
            rows[-1].double,
            modulation=replace(
                rows[-1].double.modulation,
                assay=replace(
                    rows[-1].double.modulation.assay, conditions="different temperature"
                ),
            ),
        ),
    )
    with pytest.raises(ValueError, match="context"):
        allo.assess_replicate_epistasis((*rows[:-1], changed), **arguments)


def test_diagnostic_planning_bootstrap_and_brier_credit_are_isolated():
    ackredit = pytest.importorskip("ackredit")
    from allomt._references import (
        BOOTSTRAP,
        BRIER,
        EPISTASIS,
        EXPERIMENT_INFORMATION,
        SUBSTITUENT_POPULATIONS,
    )

    prediction = population_prediction()
    plan, joint = xor_plan()
    block = allo.MechanismForecastBlock(
        "one",
        plan,
        allo.MechanismObservation(plan.question, "A", "low", "observed"),
        (0.5, 0.5),
        "frozen",
    )
    operations = (
        (
            lambda: allo.decompose_substituent_nonadditivity(
                prediction,
                observed_nonadditivity=1,
                observed_double=(("one", 0.5), ("two", 0.5)),
                provenance="observed",
            ),
            {SUBSTITUENT_POPULATIONS["id"]},
        ),
        (
            lambda: allo.plan_two_step_mechanism_measurements(
                plan, joint_likelihoods=(joint,), assumptions="declared joint model"
            ),
            {EXPERIMENT_INFORMATION["id"]},
        ),
        (
            lambda: allo.assess_mechanism_forecasts(
                (block,), independence="one test unit"
            ),
            {BRIER["id"]},
        ),
        (
            lambda: allo.assess_replicate_epistasis(
                (cycle("a"), cycle("b")),
                response="probe_only",
                independence="two independent units",
                neutral_margin=0,
            ),
            {EPISTASIS["id"], BOOTSTRAP["id"]},
        ),
    )
    for operation, expected in operations:
        with ackredit.session("isolated follow-up method"), allo.attribution():
            result = operation()
            again = operation()
            bib = ackredit.get_attribution().report("bibtex")
        for row in (result, again):
            assert row.attribution["status"] == "recorded"
            assert {r["id"] for r in row.attribution["references"]} == expected
        for ref in (
            BOOTSTRAP,
            BRIER,
            EPISTASIS,
            EXPERIMENT_INFORMATION,
            SUBSTITUENT_POPULATIONS,
        ):
            assert (ref["doi"].lower() in bib.lower()) == (ref["id"] in expected)
    with ackredit.session("one unresolved uncertainty"), allo.attribution():
        result = allo.assess_replicate_epistasis(
            (cycle("one"),),
            response="probe_only",
            independence="single unit",
            neutral_margin=0,
        )
    assert BOOTSTRAP["id"] not in {r["id"] for r in result.attribution["references"]}


def test_executed_nmr_methods_earn_only_their_own_reference():
    ackredit = pytest.importorskip("ackredit")
    from allomt._references import CHESCA, CHESPA

    for operation, expected, excluded in (
        (lambda: project((profile(1, ((0, 0), (1, 0), (0.5, 0))),)), CHESPA, CHESCA),
        (
            lambda: correlate(
                (
                    profile(1, tuple((v, 0) for v in range(4))),
                    profile(2, tuple((2 * v, 0) for v in range(4))),
                )
            ),
            CHESCA,
            CHESPA,
        ),
    ):
        with ackredit.session("NMR branch isolation"), allo.attribution():
            result = operation()
            bib = ackredit.get_attribution().report("bibtex")
        assert result.attribution["status"] == "recorded"
        assert expected["doi"] in bib and excluded["doi"] not in bib
    with ackredit.session("unresolved NMR"), allo.attribution():
        project((profile(1, ((0, 0), (0, 0), (1, 0))),))
        correlate((profile(1, ((1, 1),) * 4),))
        bib = ackredit.get_attribution().report("bibtex")
    assert CHESPA["doi"] not in bib and CHESCA["doi"] not in bib


def test_hcn4_fourth_response_diagnosis_matches_published_point_values():
    import json

    from compare_hcn4_population_cycle import INPUT, compare

    inputs = json.loads(INPUT.read_text())
    result = compare(inputs)
    states = result["state_specific_diagnosis"]["states"]
    assert [s["state_nonadditivity"] for s in states] == pytest.approx(
        [1.404284543568011, 23.6470664303694]
    )
    changed = json.loads(INPUT.read_text())
    changed["double"]["activation"] = 0.1
    updated = compare(changed)
    assert result["forecast"] == updated["forecast"]
    assert states != updated["state_specific_diagnosis"]["states"]


def test_laci_same_date_cycle_eligibility_retains_the_empirical_gap():
    import os
    from pathlib import Path

    from check_laci_cycle_blocks import coverage

    root = os.environ.get("ALLOMT_MILESTONE_DATA")
    if root is None:
        pytest.skip("optional pinned LacI metadata not supplied")
    result = coverage(Path(root) / "references/independent_allostery/laci-compiled.csv")
    assert len(result["cycles"]) == 9 and result["eligible_cycles"] == 0
    assert all(not row["matched_dates"] for row in result["cycles"])


def test_public_analytical_example_preserves_expected_outcomes():
    from compare_nmr_model_controls import run

    result = run()
    assert result["chespa"]["projections"][0]["fractional_shift"] == pytest.approx(0.5)
    assert result["one_step"]["selected_measurement_id"] is None
    assert result["two_step"]["selected_first"] == "A"
    assert result["replicate_epistasis"]["mean_epistasis"] == 2
    assert result["assembly_contrast"]["change_bounds"] == (-1.75, -0.5)
