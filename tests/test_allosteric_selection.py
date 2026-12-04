from dataclasses import replace
from types import SimpleNamespace

import pytest

from allomt import (
    AllostericCandidateEvidence,
    AllostericDesignObjective,
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    FunctionalAssay,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalReadout,
    SitePharmacophores,
    SitePoseEvaluations,
    StateKineticContext,
    StateKineticEstimate,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    assess_functional_dose_profile,
    attach_state_kinetics,
    compare_state_kinetics,
    compare_state_populations,
    select_allosteric_candidates,
)


@pytest.fixture
def objective():
    state = StatePopulationContext(
        "receptor construct",
        "active",
        "matched assignment of the active state",
        "shared receptor preparation",
        probe="probe at 1.0 uM",
    )
    dwell = StateKineticContext(state, "mean_dwell_time", "active state mean dwell")
    return AllostericDesignObjective(
        FunctionalDesignObjective(
            state.target,
            "activity",
            "probe",
            state.conditions,
            "AU",
            "uM",
            (
                FunctionalDesignCriterion(
                    "intervention_at_fixed_probe", 1, 10, minimum=2
                ),
            ),
        ),
        ConformationalDesignObjective(
            state,
            (
                ConformationalDesignCriterion("dimensionless", minimum=0.125),
                ConformationalDesignCriterion("s", minimum=0.5, kinetic_context=dwell),
            ),
        ),
    )


def _functional(
    objective, compound, dose=(1, 10), response=7, bounds=(6, 8), **overrides
):
    expected = objective.functional
    assay = FunctionalAssay(
        **{
            "target": expected.target,
            "endpoint": expected.endpoint,
            "probe": expected.probe,
            "intervention": compound,
            "conditions": expected.conditions,
            "unit": expected.unit,
            "site_id": "site:A",
            **overrides,
        }
    )
    probe, intervention = dose
    return assess_functional_dose_profile(
        assay,
        observations=(
            FunctionalDoseReadout(
                probe, 0, FunctionalReadout(4, assay.unit, "probe-only", (4, 4))
            ),
            FunctionalDoseReadout(
                probe,
                intervention,
                FunctionalReadout(response, assay.unit, "combined", bounds),
            ),
        ),
        dose_pairs=(dose,),
        concentration_unit="uM",
        neutral_margin=0.0,
    )


def _conformational(
    objective, compound, *, context=None, label=None, with_kinetics=True
):
    state = objective.conformational.context if context is None else context
    modulator = objective.modulator_label(compound) if label is None else label
    reference = StatePopulation(
        state,
        None,
        ThermodynamicQuantity(0.25, "dimensionless", (0.25, 0.25)),
        "population reference",
    )
    treated = StatePopulation(
        state,
        modulator,
        ThermodynamicQuantity(0.50, "dimensionless", (0.375, 0.625)),
        "treated population",
    )
    design = assemble_conformational_design_evidence(
        compare_state_populations(
            state, modulator=modulator, observations=(reference, treated)
        )
    )
    if not with_kinetics:
        return design
    dwell = replace(objective.conformational.criteria[1].kinetic_context, origin=state)
    kinetics = compare_state_kinetics(
        dwell,
        modulator=modulator,
        observations=(
            StateKineticEstimate(
                dwell, None, ThermodynamicQuantity(1, "s", (1, 1)), "kinetic reference"
            ),
            StateKineticEstimate(
                dwell,
                modulator,
                ThermodynamicQuantity(2, "s", (1.5, 2.5)),
                "treated dwell",
            ),
        ),
    )
    return attach_state_kinetics(design, kinetics=(kinetics,))


def test_joint_selection_keeps_source_reports_and_applies_both_objectives(objective):
    candidates = {
        "meets": AllostericCandidateEvidence(
            _functional(objective, "meets"), _conformational(objective, "meets")
        ),
        "missing": AllostericCandidateEvidence(
            conformational=_conformational(objective, "missing")
        ),
        "fails": AllostericCandidateEvidence(
            _functional(objective, "fails", response=4, bounds=(3, 5))
        ),
        "partial": AllostericCandidateEvidence(
            _functional(objective, "partial"),
            _conformational(objective, "partial", with_kinetics=False),
        ),
        "overlap": AllostericCandidateEvidence(
            _functional(objective, "overlap", response=6, bounds=(5, 7)),
            _conformational(objective, "overlap"),
        ),
    }
    result = select_allosteric_candidates(candidates, objective=objective)
    assert result.selected == ("meets",)
    assert tuple(row.candidate_id for row in result.decisions) == tuple(candidates)
    meets, missing, fails, partial, overlap = result.decisions
    assert meets.evidence is candidates["meets"]
    assert (
        meets.functional.criteria[0].comparison
        is meets.evidence.functional.comparisons[0]
    )
    assert meets.functional.criteria[0].change.bounds == (2, 4)
    assert meets.conformational.evidence is meets.evidence.conformational
    assert meets.conformational.criteria[1].change.bounds == (0.5, 1.5)
    assert (missing.status, missing.functional_match.status) == (
        "unresolved",
        "missing",
    )
    assert (fails.status, fails.conformational_match.status) == ("fails", "missing")
    assert partial.status == "unresolved"
    assert partial.conformational.criteria[1].reason == "missing_kinetic_comparison"
    assert overlap.status == "unresolved"
    assert overlap.functional.criteria[0].reason == "overlaps_required_range"


@pytest.mark.parametrize(
    ("overrides", "mismatches"),
    [
        ({"intervention": "a different compound"}, ("intervention",)),
        (
            {
                "target": "a different construct",
                "conditions": "another assay environment",
            },
            ("target", "conditions"),
        ),
        ({"probe": "a different probe"}, ("probe",)),
    ],
)
def test_mismatched_functional_reports_cannot_qualify(objective, overrides, mismatches):
    evidence = AllostericCandidateEvidence(
        _functional(objective, "compound", **overrides),
        _conformational(objective, "compound"),
    )
    (row,) = select_allosteric_candidates(
        {"compound": evidence}, objective=objective
    ).decisions
    assert row.status == "unresolved"
    assert row.functional is None
    assert row.functional_match.mismatches == mismatches
    assert row.evidence.functional is evidence.functional
    assert row.conformational.status == "meets"


def test_both_doses_and_the_concentration_unit_must_match(objective):
    evidence = AllostericCandidateEvidence(
        _functional(objective, "compound", dose=(2, 10)),
        _conformational(objective, "compound", label="compound at 5.0 uM"),
    )
    (row,) = select_allosteric_candidates(
        {"compound": evidence}, objective=objective
    ).decisions
    assert row.status == "unresolved"
    assert row.functional_match.missing == ("dose_pair",)
    assert row.functional.criteria[0].reason == "missing_dose_pair"
    assert row.conformational_match.mismatches == ("modulator_exposure",)
    assert row.conformational is None

    mismatched_unit = replace(
        evidence, functional=replace(evidence.functional, concentration_unit="nM")
    )
    (row,) = select_allosteric_candidates(
        {"compound": mismatched_unit}, objective=objective
    ).decisions
    assert row.functional_match.mismatches == ("concentration_unit",)
    assert row.functional is None


def test_conformational_context_must_match_exactly(objective):
    state = replace(objective.conformational.context, probe="probe at 2.0 uM")
    evidence = AllostericCandidateEvidence(
        _functional(objective, "compound"),
        _conformational(objective, "compound", context=state),
    )
    (row,) = select_allosteric_candidates(
        {"compound": evidence}, objective=objective
    ).decisions
    assert row.functional.status == "meets"
    assert row.conformational_match.mismatches == ("probe",)
    assert row.status == "unresolved"


def test_pose_report_keeps_native_coverage_and_requires_site_and_compound(objective):
    features = SimpleNamespace(site=SimpleNamespace(site_id="site:A"))
    hypotheses = SitePharmacophores(features, (), {"hypotheses": []}, False)
    poses = SitePoseEvaluations(hypotheses, (("compound", "pose A"),), ())
    evidence = AllostericCandidateEvidence(
        _functional(objective, "compound"),
        _conformational(objective, "compound"),
        site_poses=poses,
    )
    (row,) = select_allosteric_candidates(
        {"compound": evidence}, objective=objective
    ).decisions
    assert row.status == "meets"
    assert row.site_pose_match.status == "compatible"
    assert row.evidence.site_poses is poses

    wrong_poses = replace(poses, pose_keys=(("different compound", "pose A"),))
    wrong = replace(evidence, site_id="site:B", site_poses=wrong_poses)
    (row,) = select_allosteric_candidates(
        {"compound": wrong}, objective=objective
    ).decisions
    assert row.site_pose_match.mismatches == ("site_id", "candidate_id")
    assert row.status == "meets"

    unassigned = AllostericCandidateEvidence(site_poses=poses)
    (row,) = select_allosteric_candidates(
        {"compound": unassigned}, objective=objective
    ).decisions
    assert row.site_pose_match.status == "incomplete"
    assert row.site_pose_match.missing == ("site_id",)


def test_joint_objective_requires_exact_shared_context_and_unique_exposure(objective):
    functional = objective.functional
    with pytest.raises(ValueError, match="shared dose pair"):
        replace(
            objective,
            functional=replace(
                functional,
                criteria=functional.criteria
                + (replace(functional.criteria[0], intervention_concentration=5),),
            ),
        )
    with pytest.raises(ValueError, match="receptor construct"):
        replace(objective, functional=replace(functional, target="different construct"))
    with pytest.raises(ValueError, match="biological conditions"):
        replace(
            objective, functional=replace(functional, conditions="different conditions")
        )
    with pytest.raises(ValueError, match="must use probe"):
        replace(objective, functional=replace(functional, probe="other probe"))
