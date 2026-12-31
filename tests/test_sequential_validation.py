"""Scientific controls for the ten follow-ups commissioned under AlloMT #94."""

from dataclasses import replace
from fractions import Fraction
from itertools import product

import pytest

import allomt as allo


def plan(rows=((0.9, 0.1, 0), (0.2, 0.8, 0))):
    question = allo.AllostericMechanismQuestion("model", "WT", "M", "R", "matched")
    hypotheses = tuple(
        allo.AllostericHypothesis(key, key, 0.5, "analytic")
        for key in ("population", "exchange")
    )
    measurement = allo.MechanismMeasurement(
        "measure",
        "test",
        ("low", "high", "outside"),
        tuple(
            allo.MeasurementLikelihood(h.hypothesis_id, p)
            for h, p in zip(hypotheses, rows, strict=True)
        ),
        1,
        "slots",
        "analytic",
    )
    return allo.plan_mechanism_measurement(
        question,
        hypotheses=hypotheses,
        measurements=(measurement,),
        budget=1,
        cost_unit="slots",
    )


def test_observed_update_is_conditional_and_retains_support_failure():
    source = plan()
    observation = allo.MechanismObservation(source.question, "measure", "low", "run 1")
    result = allo.update_mechanism_hypotheses(source, observation)
    assert result.status == "updated"
    assert result.predictive_probability == pytest.approx(0.55)
    assert [h.prior_probability for h in result.hypotheses] == pytest.approx(
        [9 / 11, 2 / 11]
    )
    assert all("run 1" in h.provenance for h in result.hypotheses)
    assert source.prior == (0.5, 0.5)
    failed = allo.update_mechanism_hypotheses(
        source, replace(observation, outcome="outside")
    )
    assert failed.status == "outside_model_support" and failed.hypotheses is None
    with pytest.raises(ValueError, match="molecular"):
        allo.update_mechanism_hypotheses(
            source,
            replace(observation, question=replace(source.question, construct="mutant")),
        )
    with pytest.raises(ValueError, match="outcome"):
        allo.update_mechanism_hypotheses(
            source, replace(observation, outcome="unregistered")
        )


def robust_scenarios():
    template = plan()
    base = template.candidates[0].measurement
    scenarios = []
    for key, preferred in (("optimistic_a", "a"), ("optimistic_b", "b")):
        measurements = []
        for name in ("a", "b", "balanced"):
            values = (
                ((0.9, 0.1, 0), (0.1, 0.9, 0))
                if name == "balanced"
                else (
                    ((1, 0, 0), (0, 1, 0))
                    if name == preferred
                    else ((0.5, 0.5, 0),) * 2
                )
            )
            measurements.append(
                replace(
                    base,
                    measurement_id=name,
                    likelihoods=tuple(
                        replace(row, probabilities=p)
                        for row, p in zip(base.likelihoods, values, strict=True)
                    ),
                )
            )
        candidate = allo.plan_mechanism_measurement(
            template.question,
            hypotheses=template.hypotheses,
            measurements=measurements,
            budget=1,
            cost_unit="slots",
        )
        scenarios.append(
            allo.MechanismPlanningScenario(key, candidate, "declared sensitivity")
        )
    return tuple(scenarios)


def test_robust_choice_can_differ_from_each_scenario_winner():
    scenarios = robust_scenarios()
    assert [s.plan.selected_measurement_id for s in scenarios] == ["a", "b"]
    result = allo.assess_mechanism_planning_robustness(scenarios)
    assert not result.stable_choice and result.selected_measurement_id == "balanced"
    by_id = {r.measurement_id: r for r in result.candidates}
    assert by_id["a"].worst_regret_bits == by_id["b"].worst_regret_bits == 1
    assert 0.46 < by_id["balanced"].worst_regret_bits < 0.48
    assert (
        allo.assess_mechanism_planning_robustness(
            reversed(scenarios)
        ).selected_measurement_id
        == "balanced"
    )
    with pytest.raises(ValueError, match="share"):
        allo.assess_mechanism_planning_robustness(
            (
                scenarios[0],
                replace(scenarios[1], plan=replace(scenarios[1].plan, budget=2)),
            )
        )
    empty = replace(
        scenarios[0],
        plan=replace(scenarios[0].plan, candidates=(), selected_measurement_id=None),
    )
    assert (
        allo.assess_mechanism_planning_robustness((empty,)).selected_measurement_id
        is None
    )


def blocks(values):
    def readout(value):
        return allo.FunctionalReadout(value, "activity", "analytic frozen prediction")

    return tuple(
        allo.FunctionalPredictionBlock(str(i), readout(o), readout(b), readout(p))
        for i, (o, b, p) in enumerate(values)
    )


def gain(rows, **kwargs):
    return allo.assess_functional_prediction_gain(
        rows,
        endpoint="activity",
        independence="independent preparations; predictions frozen externally",
        **kwargs,
    )


def test_paired_gain_has_exact_known_distribution_and_keeps_single_block_unresolved():
    rows = blocks(((2, 0, 1), (2, 0, 2)))
    result = gain(rows)
    assert result.block_gains == (1, 2) and result.mean_gain == 1.5
    assert result.draws == 4 and result.resampling == "exact"
    assert result.percentile_interval == pytest.approx((1.0375, 1.9625))
    assert result.useful_gain
    assert not gain(rows, minimum_gain=1.1).useful_gain
    assert gain(rows[:1]).percentile_interval is None
    assert gain(rows[:1]).attribution == {}
    reverse = tuple(
        replace(r, baseline=r.predicted, predicted=r.baseline) for r in rows
    )
    assert gain(reverse).mean_gain == -1.5
    assert gain(reverse).percentile_interval == pytest.approx((-1.9625, -1.0375))
    assert gain(rows, max_draws=3, seed=9) == gain(rows, max_draws=3, seed=9)
    with pytest.raises(ValueError, match="unique"):
        gain((rows[0], rows[0]))


def direct_cycle():
    a = allo.ResidueSubstitution(allo.ResidueIdentity("A", "1", "A"), "V")
    b = allo.ResidueSubstitution(allo.ResidueIdentity("A", "2", "G"), "S")
    variants = []
    for name, substitutions, value in (
        ("WT", (), 1),
        ("a", (a,), 2),
        ("b", (b,), 4),
        ("ab", (a, b), 8),
    ):
        assay = allo.FunctionalAssay(
            name, "binding fitness", "ligand", "assay exposure", "matched", "fitness"
        )
        measured = allo.FunctionalReadout(
            value, "fitness", "analytic direct response", (value - 0.1, value + 0.1)
        )
        modulation = allo.assess_functional_modulation(
            assay,
            basal=None,
            probe_only=measured,
            intervention_only=None,
            combined=None,
            neutral_margin=0,
        )
        variants.append(allo.FunctionalVariant("WT", modulation, substitutions))
    return tuple(variants)


def test_direct_epistasis_preserves_absent_arms_and_response_identity():
    cycle = direct_cycle()
    result = allo.assess_mutation_epistasis(
        *cycle, neutral_margin=0.5, response="probe_only"
    )
    assert result.response == "probe_only"
    assert result.additive_modulation.value == 5
    assert result.additive_response == result.additive_modulation
    assert result.epistasis.value == 3
    assert result.epistasis.bounds == pytest.approx((2.6, 3.4))
    assert result.double_effect.modulation_change is None
    assert result.first_effect.reference.modulation.basal is None
    missing = allo.assess_mutation_epistasis(*cycle, neutral_margin=0)
    assert missing.epistasis is None
    assert missing.attribution["references"] == []
    with pytest.raises(ValueError, match="response"):
        allo.assess_mutation_epistasis(*cycle, neutral_margin=0, response="fitness")


def lineage(rows, labels, **kwargs):
    residues = (
        allo.ResidueIdentity("A", "1", rows[0][0]),
        allo.ResidueIdentity("A", "2", rows[0][1]),
    )
    ids = tuple(map(str, range(len(rows))))
    alignment = allo.ProteinAlignment(
        "0", ids, rows, residues, "synthetic grouped sequences"
    )
    return allo.assess_lineage_covariation(
        alignment,
        site=residues[:1],
        functional=residues[1:],
        lineages=labels,
        provenance="declared synthetic groups",
        reweight=False,
        **kwargs,
    )


def test_lineage_confounded_and_within_group_associations_are_distinguished():
    confounded = lineage(("AA", "AA", "CC", "CC"), ("one", "one", "two", "two"))
    pair = confounded.pairs[0]
    assert pair.pooled_bits == 1 and pair.conditional_bits == 0
    assert pair.varying_lineages == ()
    retained = lineage(("AA", "CC", "AA", "CC"), ("one", "one", "two", "two"))
    assert retained.pairs[0].conditional_bits == 1
    unsupported = lineage(("AA", "AC", "CC"), ("one", "one", "two"))
    assert unsupported.pairs[0].pooled_bits is not None
    assert unsupported.pairs[0].conditional_bits is None
    assert unsupported.pairs[0].status == "insufficient_lineage_rows"


def cards(condition="reference", interval=2):
    angles = (0, 0, 180, 180, 0, 0, 180, 180, 0)
    traces = tuple(
        allo.CardsDihedral(key, angles, (0, 180), 90, "degree") for key in ("x", "y")
    )
    trajectory = allo.CardsTrajectory(
        "model",
        condition,
        "run1",
        tuple(range(len(angles))),
        allo.ThermodynamicQuantity(interval, "ps"),
        traces,
        "analytic",
    )
    return allo.analyze_cards((trajectory,))


def test_cards_zero_dd_is_not_eligible_if_disorder_labels_are_constant():
    first, second = cards(), cards("treated")
    assert first.pairs[0].dd.normalized == 0
    result = allo.assess_cards_eligibility(
        (first, second), first="x", second="y", minimum_regime_frames=1
    )
    assert result.status == "insufficient_regime_support"
    assert result.support[0].common_frames > 0
    assert result.support[0].first_counts[1] == 0
    mismatched = allo.assess_cards_eligibility(
        (first, cards("treated", 4)), first="x", second="y"
    )
    assert mismatched.status == "incompatible" and mismatched.mismatches == (
        "frame_interval",
    )


def population(states=None):
    context = allo.BindingCycleContext(
        "two-site model", "equilibrium", allo.ThermodynamicQuantity(300, "K"), "1 mol/L"
    )
    if states is None:
        states = (
            allo.BindingPopulationState("A", "x<0", 0.75, 0.25, 0.5, "analytic"),
            allo.BindingPopulationState("B", "x>=0", 0.25, 0.75, 0.5, "analytic"),
        )
    return allo.predict_population_linkage(
        context,
        modulator="M",
        probe="R",
        states=states,
        assumptions="exhaustive equilibrium states, independent sites within each state",
    )


def test_population_formula_matches_affinity_model_and_reciprocal_symmetry():
    result = population()
    assert result.association_ratio == pytest.approx(5 / 3)
    assert [p for _, p in result.both] == pytest.approx((0.1, 0.9))
    existing = allo.predict_ensemble_linkage(
        result.context,
        modulator="M",
        probe="R",
        states=(
            allo.EnsembleBindingState("A", "x<0", 0.75, 1, 1, "analytic"),
            allo.EnsembleBindingState("B", "x>=0", 0.25, 9, 3, "analytic"),
        ),
    )
    assert result.association_ratio == existing.association_ratio
    reversed_roles = tuple(
        replace(s, modulator_only=s.probe_only, probe_only=s.modulator_only)
        for s in result.states
    )
    assert population(reversed_roles).association_ratio == result.association_ratio
    disjoint = (
        replace(result.states[0], modulator_only=1, probe_only=0),
        replace(result.states[1], modulator_only=0, probe_only=1),
    )
    assert population(disjoint).status == "no_joint_support"
    assert population(disjoint).both is None
    with pytest.raises(ValueError, match="unbound support"):
        replace(result.states[0], unbound=0)
    with pytest.raises(ValueError, match="sum to one"):
        population(result.states[:1])


def assembly(states):
    context = allo.AssemblyFunctionalContext(
        "model", "matched", "activity", "1/s", "particle_fraction", "per total particle"
    )
    return allo.bound_assembly_activity(
        context,
        exposures=("M",),
        states=states,
        assumptions="exhaustive assemblies, matched independent interval calibration",
    )


def assembly_states(unknown=False):
    return (
        allo.AssemblyActivityBounds(
            allo.AssemblyState("monomer", (("A", 1),)), (0.2, 0.6), (1, 2), "analytic"
        ),
        allo.AssemblyActivityBounds(
            allo.AssemblyState("dimer", (("A", 2),)),
            (0.4, 0.8),
            None if unknown else (4, 6),
            "analytic",
        ),
    )


def test_assembly_bounds_have_feasible_witnesses_and_match_independent_grid():
    result = assembly(assembly_states())
    assert result.activity_bounds == pytest.approx((2.2, 5.2))
    assert result.lower_fractions == (0.6, 0.4)
    assert result.upper_fractions == (0.2, 0.8)
    values = [
        float(p * a + (1 - p) * b)
        for p, a, b in product((Fraction(i, 10) for i in range(2, 7)), (1, 2), (4, 6))
    ]
    assert result.activity_bounds == (min(values), max(values))
    unknown = assembly(assembly_states(True))
    assert unknown.status == "missing_activity" and unknown.activity_bounds is None
    assert unknown.missing_activities == ("dimer",)
    absent = (
        replace(assembly_states()[0], fraction_bounds=(1, 1)),
        replace(assembly_states(True)[1], fraction_bounds=(0, 1)),
    )
    assert assembly(absent).activity_bounds == (1, 2)
    with pytest.raises(ValueError, match="feasible"):
        assembly(
            (
                replace(assembly_states()[0], fraction_bounds=(0.9, 1)),
                assembly_states()[1],
            )
        )


def test_new_literature_branches_capture_only_executed_methods():
    ackredit = pytest.importorskip("ackredit")
    expected = (
        "doi:10.1214/aos/1176344552",
        "doi:10.1371/journal.pcbi.1004771",
        "doi:10.1002/047174882x.ch2",
        "doi:10.1073/pnas.1120519109",
    )
    for _ in range(2):
        with ackredit.session("sequential validation"), allo.attribution():
            results = (
                gain(blocks(((2, 0, 1), (2, 0, 2)))),
                allo.assess_mutation_epistasis(
                    *direct_cycle(), neutral_margin=0, response="probe_only"
                ),
                lineage(("AA", "AA", "CC", "CC"), ("one", "one", "two", "two")),
                population(),
            )
        for result, reference in zip(results, expected, strict=True):
            assert result.attribution["status"] == "recorded"
            assert {r["id"] for r in result.attribution["references"]} == {reference}
            report = ackredit.Attribution.from_dict(
                result.attribution["ackredit"]
            ).report("bibtex")
            assert reference.removeprefix("doi:").lower() in report.lower()


def test_robustness_records_its_own_criterion_without_reexecuting_information():
    ackredit = pytest.importorskip("ackredit")
    scenarios = robust_scenarios()
    with ackredit.session("minimax regret"), allo.attribution():
        result = allo.assess_mechanism_planning_robustness(scenarios)
        repeated = allo.assess_mechanism_planning_robustness(scenarios)
        empty = replace(
            scenarios[0],
            plan=replace(
                scenarios[0].plan, candidates=(), selected_measurement_id=None
            ),
        )
        absent = allo.assess_mechanism_planning_robustness((empty,))
    for row in (result, repeated):
        assert row.attribution["status"] == "recorded"
        assert {r["id"] for r in row.attribution["references"]} == {
            "doi:10.1080/01621459.1951.10500768"
        }
        assert "10500768" in ackredit.Attribution.from_dict(
            row.attribution["ackredit"]
        ).report("bibtex")
    assert absent.attribution["references"] == []


def test_tiny_positive_outcome_must_not_be_reported_as_impossible():
    source = plan()
    tiny_prior = tuple(
        replace(h, prior_probability=p)
        for h, p in zip(source.hypotheses, (1e-300, 1), strict=True)
    )
    measurement = source.candidates[0].measurement
    tiny_rows = tuple(
        replace(row, probabilities=p)
        for row, p in zip(
            measurement.likelihoods, ((1e-300, 1, 0), (0, 1, 0)), strict=True
        )
    )
    with pytest.raises(ValueError, match="underflows"):
        allo.plan_mechanism_measurement(
            source.question,
            hypotheses=tiny_prior,
            measurements=(replace(measurement, likelihoods=tiny_rows),),
            budget=1,
            cost_unit="slots",
        )


def test_substituent_contract_is_distinct_and_records_original_method():
    source = population()
    states = tuple(
        allo.SubstituentPopulationState(
            row.state,
            row.definition,
            row.unbound,
            row.modulator_only,
            row.probe_only,
            row.provenance,
        )
        for row in source.states
    )
    kwargs = dict(
        scaffold="S",
        first_substitution="A",
        second_substitution="B",
        states=states,
        assumptions="within-state additivity and saturated ligands",
    )
    result = allo.predict_substituent_population_linkage(source.context, **kwargs)
    assert result.nonadditivity_ratio == pytest.approx(5 / 3)
    assert result.double_substituted == source.both
    with pytest.raises(TypeError, match="SubstituentPopulationState"):
        allo.predict_substituent_population_linkage(
            source.context, **{**kwargs, "states": source.states}
        )
    with pytest.raises(ValueError, match="scaffold-bound"):
        replace(states[0], scaffold_bound=0)
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("substituent population"), allo.attribution():
        results = [
            allo.predict_substituent_population_linkage(source.context, **kwargs)
            for _ in range(2)
        ]
    for result in results:
        assert result.attribution["status"] == "recorded"
        assert {r["id"] for r in result.attribution["references"]} == {
            "doi:10.1016/j.bpj.2020.07.038"
        }
        assert "2020.07.038" in ackredit.Attribution.from_dict(
            result.attribution["ackredit"]
        ).report("bibtex")


def test_hcn4_reproduction_does_not_consume_the_fourth_response(monkeypatch):
    import json
    from copy import deepcopy
    from pathlib import Path

    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    from compare_hcn4_population_cycle import INPUT, compare

    inputs = json.loads(INPUT.read_text())
    result = compare(inputs)
    assert result["forecast"]["gamma_transition"] == pytest.approx(9.6, abs=0.1)
    assert result["comparison"]["gamma_from_affinities"] == pytest.approx(19.6, abs=0.1)
    assert result["forecast"]["predicted_double_activation"] == pytest.approx(
        0.02, abs=0.01
    )
    changed = deepcopy(inputs)
    changed["double"].update(kd=1000, activation=0.9)
    changed["published"].update(gamma12=1000, gamma_experimental=0.1)
    assert compare(changed)["forecast"] == result["forecast"]
    assert compare(changed)["comparison"] != result["comparison"]


def test_common_frame_cards_support_is_sensitive_to_alignment_not_just_marginals(
    monkeypatch,
):
    from pathlib import Path

    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    from compare_cards import controls

    data = controls()
    rows = (data["offset bursts"], data["synchronous bursts"])
    result = allo.assess_cards_eligibility(
        rows, first="A", second="B", minimum_regime_frames=25
    )
    assert result.status == "supported"
    assert all(
        min(row.first_counts + row.second_counts) >= 25 for row in result.support
    )
    reversed_pair = allo.assess_cards_eligibility(
        rows, first="B", second="A", minimum_regime_frames=25
    )
    assert [r.first_counts for r in result.support] == [
        r.second_counts for r in reversed_pair.support
    ]
    with pytest.raises(ValueError, match="unique"):
        allo.assess_cards_eligibility((rows[0], rows[0]), first="A", second="B")


def test_lineage_weighting_keeps_global_masses_and_does_not_claim_apc():
    source = lineage(("AA", "AA", "CC", "CC"), ("one", "one", "two", "two"))
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("lineage weighting"), allo.attribution():
        result = allo.assess_lineage_covariation(
            source.alignment,
            site=(source.pairs[0].site,),
            functional=(source.pairs[0].functional,),
            lineages=source.lineages,
            provenance="known groups",
            reweight=True,
        )
    assert result.weights == (0.5, 0.5, 0.5, 0.5)
    assert result.lineage_support == (("one", 2, 1.0), ("two", 2, 1.0))
    assert result.pairs[0].conditional_bits == 0
    assert {r["id"] for r in result.attribution["references"]} == {
        "doi:10.1002/047174882x.ch2",
        "doi:10.1073/pnas.1111471108",
    }


def test_unaffordable_experiments_have_no_regret_decision():
    original = plan()
    blocked = allo.plan_mechanism_measurement(
        original.question,
        hypotheses=original.hypotheses,
        measurements=tuple(row.measurement for row in original.candidates),
        budget=0,
        cost_unit="slots",
    )
    result = allo.assess_mechanism_planning_robustness(
        (
            allo.MechanismPlanningScenario(
                "no-budget", blocked, "declared resource limit"
            ),
        )
    )
    assert result.selected_measurement_id is None
    assert result.candidates[0].worst_regret_bits is None
    assert result.attribution["references"] == []
