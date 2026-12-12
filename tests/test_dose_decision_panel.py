import json
from dataclasses import asdict, replace

import pytest

from allomt import (
    AllostericDoseObjective,
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    DesignDecisionExecutionFailure,
    DoseSelectivityReference,
    FixedProbeDoseProfile,
    FixedProbeResponseObjective,
    FunctionalAssay,
    FunctionalContext,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalReadout,
    StatePopulationContext,
    assess_functional_dose_profile,
    evaluate_dose_selectivity_panel,
    select_allosteric_doses,
)


def _fixed_goal(receptor, **thresholds):
    return FixedProbeResponseObjective(
        receptor, "response", "probe at EC20", "assay", "AU", **thresholds
    )


def _readout(value):
    return FunctionalReadout(value, "AU", "control", (value, value))


def _fixed_profile(goal, doses, *, candidate="ligand"):
    return FixedProbeDoseProfile(
        FunctionalAssay(
            goal.target,
            goal.endpoint,
            goal.probe,
            candidate,
            goal.conditions,
            goal.unit,
        ),
        "uM",
        {dose: _readout(value) for dose, value in doses.items()},
    )


@pytest.fixture
def study():
    target = _fixed_goal("R1", minimum=2)
    comparator = _fixed_goal("R2", maximum=1)
    objective = AllostericDoseObjective(
        "target", (1, 2, 3), "uM", {"target": target, "comparator": comparator}
    )
    profiles = {
        "target": _fixed_profile(target, {1: 3, 2: 3, 3: 3}),
        "comparator": _fixed_profile(comparator, {1: 0.5, 2: 3}),
    }
    return objective, profiles


def _reference(objective, case_id, dose, expected, group="source"):
    return DoseSelectivityReference(
        case_id,
        group,
        "ligand",
        objective,
        dose,
        expected,
        "reference record",
        "criterion evidence",
    )


def test_frozen_contexts_prevent_rescoring_a_stale_decision(study):
    objective, profiles = study
    report = select_allosteric_doses({"ligand": profiles}, objective=objective)
    original = _reference(objective, "original", 1, "meets")
    stricter = replace(objective.contexts["comparator"], maximum=0.25)
    with pytest.raises(TypeError):
        objective.contexts["comparator"] = stricter
    with pytest.raises(TypeError):
        report.objective.contexts.update(comparator=stricter)
    with pytest.raises(TypeError):
        original.objective.contexts |= {"comparator": stricter}

    assert report.objective.contexts["comparator"].maximum == 1
    assert report.candidates[0].doses[0].status == "meets"
    changed = replace(objective, contexts=dict(objective.contexts, comparator=stricter))
    reference = _reference(changed, "tight", 1, "fails")
    with pytest.raises(ValueError, match="frozen dose objective"):
        evaluate_dose_selectivity_panel((reference,), reports={"tight": report})
    fresh = select_allosteric_doses({"ligand": profiles}, objective=changed)
    panel = evaluate_dose_selectivity_panel((reference,), reports={"tight": fresh})
    assert panel.cases[0].selectivity == "fails"
    payload = json.loads(json.dumps(asdict(panel)))
    exported = payload["cases"][0]["reference"]["objective"]
    assert exported["contexts"]["comparator"]["maximum"] == 0.25


def test_panel_uses_exact_exposures_and_keeps_uncertain_references_out_of_accuracy(
    study,
):
    objective, profiles = study
    full = select_allosteric_doses({"ligand": profiles}, objective=objective)
    masked = select_allosteric_doses(
        {"ligand": {"target": profiles["target"]}}, objective=objective
    )
    references = (
        _reference(objective, "selective", 1, "meets"),
        _reference(objective, "cross-active", 2, "fails"),
        _reference(objective, "unknown", 3, "unresolved"),
        _reference(objective, "blinded", 1, "meets", group="controls"),
        _reference(objective, "not run", 1, "meets", group="controls"),
        _reference(objective, "failed", 2, "fails", group="controls"),
    )
    failure = DesignDecisionExecutionFailure("profile acquisition failed")
    reports = {reference.case_id: full for reference in references[:3]}
    reports.update({"blinded": masked, "failed": failure})
    panel = evaluate_dose_selectivity_panel(references, reports=reports)
    assert [(row.selectivity, row.target_only) for row in panel.cases] == [
        ("meets", "meets"),
        ("fails", "meets"),
        ("unresolved", "meets"),
        ("unresolved", "meets"),
        ("not_run", "not_run"),
        ("execution_failed", "execution_failed"),
    ]
    assert panel.cases[1].decision is full.candidates[0].doses[1]
    assert panel.cases[3].matches["comparator"].status == "missing"
    assert panel.cases[-1].failure is failure
    full_summary, baseline, paired = (
        panel.overall.selectivity,
        panel.overall.target_only,
        panel.overall.paired,
    )
    assert (
        full_summary.resolved_references,
        full_summary.calls_on_resolved_references,
    ) == (5, 2)
    assert (
        full_summary.resolved_reference_coverage,
        full_summary.agreement_among_calls,
    ) == (0.4, 1)
    assert (baseline.resolved_reference_coverage, baseline.agreement_among_calls) == (
        0.6,
        pytest.approx(2 / 3),
    )
    assert baseline.false_selections == 1
    assert baseline.outcomes[2].meets == 1
    assert (
        paired.both_called,
        paired.only_selectivity_correct,
        paired.only_target_called,
        paired.neither_called,
    ) == (2, 1, 1, 2)
    assert panel.groups["source"].selectivity.resolved_reference_coverage == 1
    assert panel.groups["controls"].selectivity.agreement_among_calls is None


def test_panel_retains_incompatible_comparator_profiles(study):
    objective, profiles = study
    comparator = profiles["comparator"]
    incompatible = dict(
        profiles,
        comparator=replace(
            comparator, assay=replace(comparator.assay, probe="different probe")
        ),
    )
    report = select_allosteric_doses({"ligand": incompatible}, objective=objective)
    (row,) = evaluate_dose_selectivity_panel(
        (_reference(objective, "mismatch", 2, "fails"),), reports={"mismatch": report}
    ).cases
    assert row.matches["comparator"].mismatches == ("probe",)
    assert row.selectivity == "unresolved"
    assert row.target_only == "meets"
    assert row.decision.contexts["comparator"] is None


def test_baseline_retains_target_conformation_when_required():
    primary = FunctionalContext(
        FunctionalDesignObjective(
            "R1",
            "current",
            "probe",
            "assay",
            "AU",
            "uM",
            (
                FunctionalDesignCriterion(
                    "intervention_at_fixed_probe", 1, 2, minimum=1
                ),
            ),
        )
    )
    comparison = _fixed_goal("R2", maximum=1)
    state = ConformationalDesignObjective(
        StatePopulationContext(
            "R1", "active", "stated active state", "assay", probe="probe at 1.0 uM"
        ),
        (ConformationalDesignCriterion("dimensionless", minimum=0.1),),
    )
    objective = AllostericDoseObjective(
        "target",
        (2,),
        "uM",
        {"target": primary, "comparator": comparison},
        target_states={2: state},
    )
    profile = assess_functional_dose_profile(
        FunctionalAssay("R1", "current", "probe", "ligand", "assay", "AU"),
        observations=(
            FunctionalDoseReadout(1, 0, _readout(1)),
            FunctionalDoseReadout(1, 2, _readout(4)),
        ),
        dose_pairs=((1, 2),),
        concentration_unit="uM",
        neutral_margin=0,
    )
    selection = select_allosteric_doses(
        {
            "ligand": {
                "target": profile,
                "comparator": _fixed_profile(comparison, {2: 0.5}),
            }
        },
        objective=objective,
    )
    (row,) = evaluate_dose_selectivity_panel(
        (_reference(objective, "target missing state", 2, "unresolved"),),
        reports={"target missing state": selection},
    ).cases
    assert row.decision.contexts["target"].status == "meets"
    assert row.decision.joint_target.conformational is None
    assert (row.selectivity, row.target_only) == ("unresolved", "unresolved")
    with pytest.raises(TypeError):
        del objective.target_states[2]
    with pytest.raises(TypeError):
        selection.objective.target_states.clear()
    assert row.reference.objective.target_states == {2: state}
    assert replace(objective, target_states={}) != objective
    exported = json.loads(json.dumps(asdict(row.reference)))["objective"]
    assert exported["target_states"]["2.0"]["context"]["state"] == "active"


def test_rejects_objective_candidate_and_concentration_mismatches(study):
    objective, profiles = study
    selection = select_allosteric_doses({"ligand": profiles}, objective=objective)
    reference = _reference(objective, "fixed", 2, "fails")
    with pytest.raises(ValueError, match="frozen dose objective"):
        changed = replace(objective, concentration_unit="nM")
        evaluate_dose_selectivity_panel(
            (reference,), reports={"fixed": replace(selection, objective=changed)}
        )
    with pytest.raises(ValueError, match="declared candidate once"):
        evaluated_other = select_allosteric_doses(
            {"different": {}}, objective=objective
        )
        evaluate_dose_selectivity_panel(
            (reference,), reports={"fixed": evaluated_other}
        )
    with pytest.raises(ValueError, match="declared concentration once"):
        missing = replace(
            selection.candidates[0], doses=selection.candidates[0].doses[:1]
        )
        evaluate_dose_selectivity_panel(
            (reference,), reports={"fixed": replace(selection, candidates=(missing,))}
        )
    with pytest.raises(ValueError, match="frozen dose grid"):
        replace(reference, concentration=10)
