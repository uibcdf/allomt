"""Independent numerical and attribution controls for AlloMT #96."""

from dataclasses import replace
from math import sqrt
from pathlib import Path

import pytest
from test_nmr_model_discrimination import cycle, nmr_context, profile, xor_plan

import allomt as allo


def svd(rows, **kwargs):
    return allo.decompose_chesca_shifts(
        nmr_context(),
        conditions=("apo", "A", "B"),
        profiles=rows,
        reference_condition="apo",
        array_backend=pytest.importorskip("numpy"),
        **kwargs,
    )


def svd_rows():
    return tuple(
        profile(i, ((10, 100), (10 + a, 100), (10 + b, 100)))
        for i, (a, b) in enumerate(((1, 0), (-1, 0), (0, 1), (0, -1)), 1)
    )


def test_svd_known_rank_degeneracy_and_reconstruction():
    result = svd(svd_rows())
    assert result.singular_values == pytest.approx((sqrt(2), sqrt(2)))
    assert result.variance_fractions == pytest.approx((0.5, 0.5))
    assert result.rank == 2 and result.degenerate_components == ((0, 1),)
    assert result.column_means == (0, 0)
    assert result.relative_reconstruction_error < 1e-14
    for i, row in enumerate(result.centered_shifts):
        for j, value in enumerate(row):
            assert sum(
                a * b
                for a, b in zip(
                    result.residue_scores[i], result.condition_loadings[j], strict=True
                )
            ) == pytest.approx(value)
    # A constant residue baseline cancels before SVD, independently of its size.
    offset = tuple(
        replace(
            p, shifts=tuple(allo.AmideShift(s.proton + i, s.nitrogen) for s in p.shifts)
        )
        for i, p in enumerate(svd_rows())
    )
    assert svd(offset).singular_values == pytest.approx(result.singular_values)


def test_svd_missing_zero_variance_budget_and_reference_are_explicit():
    missing = profile(9, (None, (1, 0), (2, 0)))
    constant = profile(10, ((1, 0),) * 3)
    result = svd((missing, constant))
    assert (
        result.status == "no_complete_profiles"
        and result.attribution["references"] == []
    )
    same = tuple(profile(i, ((0, 0), (1, 0), (2, 0))) for i in (1, 2))
    assert svd(same).status == "zero_variance"
    with pytest.raises(ValueError, match="budget"):
        svd(svd_rows(), max_matrix_cells=7)
    with pytest.raises(ValueError, match="reference"):
        allo.decompose_chesca_shifts(
            nmr_context(),
            conditions=("apo", "A", "B"),
            profiles=svd_rows(),
            reference_condition="absent",
            array_backend=None,
        )


def condition_case():
    # Two orthogonal condition patterns across four residues, each repeated twice.
    columns = ((1, -1, 0, 0), (2, -2, 0, 0), (0, 0, 1, -1), (0, 0, 2, -2))
    rows = tuple(
        profile(i, tuple((v, 0) for v in values))
        for i, values in enumerate(zip(*columns), 1)
    )
    conditions = ("a", "b", "c", "d")
    analysis = allo.analyze_chesca_correlations(
        nmr_context(), conditions=conditions, profiles=rows
    )
    labels = tuple(
        allo.NMRConditionLabel(c, binding, active, "independent declared labels")
        for c, binding, active in zip(
            conditions,
            ("unbound", "unbound", "bound", "bound"),
            ("low", "high", "low", "high"),
            strict=True,
        )
    )
    return analysis, tuple(r.residue for r in rows), labels


def test_condition_partition_compares_independent_labels_without_fitting():
    analysis, residues, labels = condition_case()
    result = allo.compare_chesca_condition_groups(
        analysis, residues=residues, labels=labels, absolute_correlation_cutoff=0.98
    )
    assert result.condition_clusters == (("a", "b"), ("c", "d"))
    assert result.binding_partition_matches is True
    assert result.activity_partition_matches is False
    unknown = allo.compare_chesca_condition_groups(
        analysis,
        residues=residues,
        labels=tuple(replace(x, activity_group=None) for x in labels),
        absolute_correlation_cutoff=0.98,
    )
    assert unknown.activity_partition_matches is None
    with pytest.raises(ValueError, match="ordered"):
        allo.compare_chesca_condition_groups(
            analysis,
            residues=residues,
            labels=labels[::-1],
            absolute_correlation_cutoff=0.98,
        )


def test_constant_condition_withholds_functional_partition():
    analysis, residues, labels = condition_case()
    rows = tuple(
        replace(p, shifts=(allo.AmideShift(0, 0), *p.shifts[1:]))
        for p in analysis.profiles
    )
    changed = allo.analyze_chesca_correlations(
        nmr_context(), conditions=analysis.conditions, profiles=rows
    )
    result = allo.compare_chesca_condition_groups(
        changed, residues=residues, labels=labels, absolute_correlation_cutoff=0.98
    )
    assert result.status == "unresolved_condition_variation"
    assert result.binding_partition_matches is None


def block(name, reference_axis=1, perturbation=0.5, offset=0, missing=False):
    values = (
        (offset, 100),
        (offset + reference_axis, 100),
        (offset + perturbation, 100),
    )
    return allo.NMRShiftBlock(
        name,
        (profile(1, values), profile(2, (None, *values[1:]) if missing else values)),
        "paired experimental block",
    )


def replicate(blocks, **kwargs):
    return allo.assess_chespa_replicates(
        nmr_context(),
        reference="apo",
        activated="active",
        perturbed="perturbed",
        blocks=blocks,
        independence="separate complete experiments",
        **kwargs,
    )


def test_paired_chespa_cancels_offsets_and_preserves_missing_residues():
    result = replicate(
        (
            block("a", offset=100),
            block("b", offset=-100),
            block("c", offset=1000, missing=True),
        )
    )
    assert result.draws == 27 and result.resampling == "exact"
    assert result.residues[0].fractional_shift_interval == pytest.approx((0.5, 0.5))
    assert result.residues[1].status == "missing_assignment"
    assert result.residues[1].fractional_shift_interval is None
    assert replicate((block("a"),)).residues[0].status == "single_block"


def test_chespa_projects_mean_and_withholds_unstable_denominator():
    result = replicate(
        (
            block("a", reference_axis=1, perturbation=1),
            block("b", reference_axis=3, perturbation=0),
        )
    )
    # Ratio of averaged shifts = 0.5/2, unlike mean of ratios = 0.5.
    assert result.residues[0].projection_of_mean.fractional_shift == 0.25
    unstable = replicate((block("a", reference_axis=0), block("b", reference_axis=1)))
    assert unstable.draws == 4 and unstable.residues[0].valid_resamples == 3
    assert unstable.residues[0].status == "unstable_reference"
    assert unstable.residues[0].fractional_shift_interval is None
    rows = tuple(block(str(i), perturbation=i / 4) for i in range(4))
    a, b = replicate(rows, max_draws=31, seed=7), replicate(rows, max_draws=31, seed=7)
    assert a.resampling == "monte_carlo" and a.residues == b.residues
    with pytest.raises(ValueError, match="unique"):
        replicate((rows[0], rows[0]))


def test_unresolved_replicates_do_not_claim_resampling():
    result = replicate((block("a", reference_axis=0), block("b", reference_axis=0)))
    assert result.draws == 0 and result.resampling == "not_run"
    assert all(r.status == "unresolved_reference" for r in result.residues)
    assert result.attribution["references"] == []


def mutation_result(values, bounds=0):
    template = cycle("analytic")
    variants = []
    for v, value in zip(
        (template.reference, template.first, template.second, template.double),
        values,
        strict=True,
    ):
        readout = (
            None
            if value is None
            else allo.FunctionalReadout(
                value,
                "fitness",
                "declared response",
                None if bounds is None else (value - bounds, value + bounds),
            )
        )
        variants.append(
            replace(v, modulation=replace(v.modulation, probe_only=readout))
        )
    return allo.assess_mutation_epistasis(
        *variants, response="probe_only", neutral_margin=0
    )


@pytest.mark.parametrize(
    "values,expected",
    [
        ((0, 1, 2, 3), "no_sign_reversal"),
        ((0, 2, 1, 1.5), "single_sign"),
        ((0, 1, 1, 0), "reciprocal_sign"),
    ],
)
def test_sign_epistasis_matches_background_directions(values, expected):
    result = allo.classify_mutation_sign_epistasis(
        mutation_result(values), neutral_margin=0
    )
    assert result.point_class == expected and result.bounded_class == expected
    transformed = allo.classify_mutation_sign_epistasis(
        mutation_result(tuple(2**v for v in values)), neutral_margin=0
    )
    assert transformed.point_class == expected


def test_sign_epistasis_neutral_missing_and_uncertainty_are_not_negative_evidence():
    uncertain = allo.classify_mutation_sign_epistasis(
        mutation_result((0, 1, 1, 0), bounds=2), neutral_margin=0
    )
    assert (
        uncertain.point_class == "reciprocal_sign"
        and uncertain.bounded_class == "unresolved"
    )
    neutral = allo.classify_mutation_sign_epistasis(
        mutation_result((0, 0, 1, 0)), neutral_margin=0
    )
    assert neutral.point_class == "unresolved"
    missing = allo.classify_mutation_sign_epistasis(
        mutation_result((0, 1, 1, None)), neutral_margin=0
    )
    assert (
        missing.point_class == "unresolved" and missing.attribution["references"] == []
    )


def adaptive():
    plan, joint = xor_plan()
    return allo.plan_two_step_mechanism_measurements(
        plan, joint_likelihoods=(joint,), assumptions="paired dependence supplied"
    )


def test_observed_adaptive_branch_uses_joint_dependence():
    plan = adaptive()
    first = allo.MechanismObservation(plan.plan.question, "A", "low", "first observed")
    second = allo.MechanismObservation(
        plan.plan.question, "B", "high", "second observed"
    )
    waiting = allo.update_two_step_mechanism_hypotheses(plan, first)
    assert (
        waiting.status == "awaiting_second"
        and waiting.next_measurement.measurement_id == "B"
    )
    assert [h.prior_probability for h in waiting.hypotheses] == [0.5, 0.5]
    result = allo.update_two_step_mechanism_hypotheses(plan, first, second)
    assert [h.prior_probability for h in result.hypotheses] == [0, 1]
    assert result.first_probability == result.conditional_second_probability == 0.5
    assert result.joint_probability == 0.25 and result.attribution["references"] == []
    with pytest.raises(ValueError, match="selected branch"):
        allo.update_two_step_mechanism_hypotheses(plan, first, first)
    with pytest.raises(ValueError, match="question"):
        allo.update_two_step_mechanism_hypotheses(
            plan, replace(first, question=replace(first.question, target="wrong"))
        )


def test_observation_outside_first_or_joint_support_has_no_posterior():
    template, joint = xor_plan()
    measurements = tuple(
        replace(
            c.measurement,
            outcomes=("low", "high", "absent"),
            likelihoods=tuple(
                replace(r, probabilities=(*r.probabilities, 0))
                for r in c.measurement.likelihoods
            ),
        )
        for c in template.candidates
    )
    base = allo.plan_mechanism_measurement(
        template.question,
        hypotheses=template.hypotheses,
        measurements=measurements,
        budget=2,
        cost_unit="slots",
    )
    joint = replace(
        joint,
        likelihoods=(
            allo.MeasurementLikelihood("concerted", (0.5, 0, 0, 0, 0.5, 0, 0, 0, 0)),
            allo.MeasurementLikelihood("decoupled", (0, 0.5, 0, 0.5, 0, 0, 0, 0, 0)),
        ),
    )
    plan = allo.plan_two_step_mechanism_measurements(
        base,
        joint_likelihoods=(joint,),
        assumptions="zero-support outcomes explicitly retained",
    )
    first = allo.MechanismObservation(
        base.question, "A", "absent", "unexpected first outcome"
    )
    result = allo.update_two_step_mechanism_hypotheses(plan, first)
    assert result.status == "outside_model_support" and result.hypotheses is None
    assert result.joint_probability == 0
    second = allo.MechanismObservation(
        base.question, "B", "absent", "unexpected second outcome"
    )
    result = allo.update_two_step_mechanism_hypotheses(
        plan, replace(first, outcome="low"), second
    )
    assert result.status == "outside_joint_support" and result.hypotheses is None
    assert result.joint_probability == result.conditional_second_probability == 0


def forecast_assessment():
    template, _ = xor_plan()
    blocks = []
    # Each distinct vector occurs four times and exactly matches its frequency.
    for p, outcomes in (
        (0.75, ("low", "low", "low", "high")),
        (0.25, ("low", "high", "high", "high")),
    ):
        m = template.candidates[0].measurement
        m = replace(
            m,
            likelihoods=tuple(
                replace(r, probabilities=(p, 1 - p)) for r in m.likelihoods
            ),
        )
        plan = allo.plan_mechanism_measurement(
            template.question,
            hypotheses=template.hypotheses,
            measurements=(m,),
            budget=1,
            cost_unit="slots",
        )
        for outcome in outcomes:
            blocks.append(
                allo.MechanismForecastBlock(
                    str(len(blocks)),
                    plan,
                    allo.MechanismObservation(
                        plan.question, "A", outcome, "independent observed block"
                    ),
                    (0.5, 0.5),
                    "declared before outcome",
                )
            )
    return allo.assess_mechanism_forecasts(
        blocks, independence="eight separate complete experiments"
    )


def test_murphy_exact_partition_and_baseline_use_multiclass_convention():
    assessment = forecast_assessment()
    result = allo.decompose_mechanism_forecast_quality(assessment)
    assert (
        result.reliability,
        result.resolution,
        result.uncertainty,
        result.brier_score,
    ) == (0, 0.125, 0.5, 0.375)
    assert result.closure_error == 0 and result.status == "descriptive_partition"
    baseline = allo.decompose_mechanism_forecast_quality(
        assessment, forecast="baseline"
    )
    assert baseline.brier_score == 0.5 and baseline.resolution == 0
    sparse = allo.decompose_mechanism_forecast_quality(assessment, minimum_group_size=5)
    assert sparse.sparse_groups == (0, 1) and sparse.status == "sparse_groups"


def route_model(edges, values=0.5):
    reference = allo.ReceptorContext("analytic", "monomer", tuple(range(4)))
    matrix = tuple(tuple(1 if i == j else values for j in range(4)) for i in range(4))
    return allo.CommunicationModel(
        reference, (0, 1, 2, 3), edges, matrix, "fixed analytical contacts"
    )


def masks(model, **kwargs):
    return allo.assess_paired_route_masks(
        model,
        reference=model.receptor,
        source_atom=0,
        target_atom=3,
        first_atom=1,
        second_atom=2,
        graph_backend=pytest.importorskip("networkx"),
        **kwargs,
    )


def test_paired_route_masks_resolve_parallel_and_serial_connectivity():
    parallel = masks(route_model(((0, 1), (1, 3), (0, 2), (2, 3))))
    assert parallel.connectivity_pattern == "joint_only_disconnection"
    assert [o.relative_path_strength for o in parallel.outcomes] == [1, 1, 1, 0]
    assert parallel.relative_strength_interaction == -1
    serial = masks(route_model(((0, 1), (1, 2), (2, 3))))
    assert serial.connectivity_pattern == "either_single_disconnects"
    assert serial.relative_strength_interaction == 1
    disconnected = masks(route_model(((0, 1), (2, 3))))
    assert disconnected.connectivity_pattern == "baseline_disconnected"
    assert disconnected.relative_strength_interaction is None


def test_route_masks_preserve_axis_mapping_and_endpoint_validation():
    model = route_model(((0, 1), (1, 3), (0, 2), (2, 3)))
    reordered = replace(model, node_atoms=(3, 2, 1, 0))
    assert masks(reordered).relative_strength_interaction == -1
    with pytest.raises(ValueError, match="distinct"):
        allo.assess_paired_route_masks(
            model,
            reference=model.receptor,
            source_atom=0,
            target_atom=3,
            first_atom=0,
            second_atom=2,
            graph_backend=pytest.importorskip("networkx"),
        )


def test_route_numeric_underflow_is_not_disconnection():
    model = route_model(((0, 1), (1, 3), (0, 2), (2, 3)))
    matrix = (
        (1, 0.5, 1e-300, 0),
        (0.5, 1, 0, 0.5),
        (1e-300, 0, 1, 1e-300),
        (0, 0.5, 1e-300, 1),
    )
    result = masks(replace(model, correlations=matrix))
    assert (
        result.outcomes[1].connected
        and result.outcomes[1].status == "below_float_range"
    )
    assert result.outcomes[1].relative_path_strength is None
    assert result.relative_strength_interaction is None


def test_deposit_parser_preserves_nucleus_order_and_quarantines_ambiguous_names(
    tmp_path,
    monkeypatch,
):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    from compare_pka_nmr_panel import parse_table

    path = tmp_path / "assigned.list"
    path.write_text("Assignment w1 w2\nA10N-HN 120.0 8.2\nG11N-NH 108.0 7.4\n")
    rows, rejected = parse_table(path)
    assert rows[(10, "A")] == allo.AmideShift(8.2, 120)
    assert rejected == [
        {"line": 3, "assignment": "G11N-NH", "reason": "unrecognized_assignment"}
    ]
    path.write_text("A10N-HN 120 8.2\nA10N-HN 119 8.1\n")
    with pytest.raises(ValueError, match="duplicate"):
        parse_table(path)


def test_new_methods_record_only_executed_credit_in_real_ackredit_sessions():
    ackredit = pytest.importorskip("ackredit")
    from allomt._references import (
        BOOTSTRAP,
        BRIER,
        BRIER_PARTITION,
        CHESCA,
        CHESPA,
        EPISTASIS,
        NETWORK,
        SIGN_EPISTASIS,
        WISP,
    )

    assessment, mutation = forecast_assessment(), mutation_result((0, 1, 1, 0))
    condition_analysis, residues, labels = condition_case()
    plan = adaptive()
    operations = (
        (lambda: svd(svd_rows()), {CHESCA["id"]}),
        (
            lambda: allo.compare_chesca_condition_groups(
                condition_analysis,
                residues=residues,
                labels=labels,
                absolute_correlation_cutoff=0.98,
            ),
            {CHESCA["id"]},
        ),
        (lambda: replicate((block("a"), block("b"))), {CHESPA["id"], BOOTSTRAP["id"]}),
        (lambda: replicate((block("a"),)), {CHESPA["id"]}),
        (
            lambda: allo.classify_mutation_sign_epistasis(mutation, neutral_margin=0),
            {SIGN_EPISTASIS["id"]},
        ),
        (
            lambda: allo.decompose_mechanism_forecast_quality(assessment),
            {BRIER_PARTITION["id"]},
        ),
        (lambda: masks(route_model(((0, 1), (1, 3), (0, 2), (2, 3)))), {NETWORK["id"]}),
        (
            lambda: allo.update_two_step_mechanism_hypotheses(
                plan,
                allo.MechanismObservation(plan.plan.question, "A", "low", "observed"),
            ),
            set(),
        ),
    )
    refs = (
        BOOTSTRAP,
        BRIER,
        BRIER_PARTITION,
        CHESCA,
        CHESPA,
        EPISTASIS,
        NETWORK,
        SIGN_EPISTASIS,
        WISP,
    )
    for operation, expected in operations:
        with ackredit.session("isolated R19 operation"), allo.attribution():
            result = operation()
            bib = ackredit.get_attribution().report("bibtex")
        actual = {r["id"] for r in result.attribution["references"] if r.get("doi")}
        assert actual == expected
        software = {
            r["title"]
            for r in result.attribution["references"]
            if r["type"] == "software"
        }
        if result.attribution["operation"].endswith("decompose_chesca_shifts"):
            assert software == {"NumPy"}
        elif result.attribution["operation"].endswith("assess_paired_route_masks"):
            assert software == {"NetworkX"}
        else:
            assert not software
        for ref in refs:
            assert (ref["doi"].lower() in bib.lower()) == (ref["id"] in expected)


def test_grb2_observed_cycles_do_not_earn_rank_association_or_scipy_credit(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    from compare_grb2_interventions import DOI, cite

    from allomt._references import SIGN_EPISTASIS

    ackredit = pytest.importorskip("ackredit")
    cycle_result = mutation_result((0, 1, 1, 0))
    with ackredit.session("observed GRB2 sign classification"), allo.attribution():
        cite(ackredit, "observations")
        allo.classify_mutation_sign_epistasis(cycle_result, neutral_margin=0)
        bib = ackredit.get_attribution().report("bibtex")
    assert DOI in bib and SIGN_EPISTASIS["doi"] in bib
    assert "10.2307/1412159" not in bib and "scipy" not in bib.lower()
