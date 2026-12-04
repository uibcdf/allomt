from dataclasses import replace

import pytest

from allomt import (
    AllostericDoseObjective,
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    FixedProbeDoseProfile,
    FixedProbeResponseObjective,
    FunctionalAssay,
    FunctionalContext,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalReadout,
    FunctionalSelectivityCriterion,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    assess_functional_dose_profile,
    compare_state_populations,
    select_allosteric_doses,
)


def _reported_objective(target, **thresholds):
    return FixedProbeResponseObjective(
        target,
        "normalized response",
        "EC20 glutamate in this receptor",
        "matched assay protocol",
        "percent of reference",
        **thresholds,
    )


def _assay(context, compound):
    return FunctionalAssay(
        context.target,
        context.endpoint,
        context.probe,
        compound,
        context.conditions,
        context.unit,
    )


def _reported(context, compound, observations):
    return FixedProbeDoseProfile(
        _assay(context, compound),
        "uM",
        {
            dose: FunctionalReadout(value, context.unit, "source", bounds)
            for dose, (value, bounds) in observations.items()
        },
    )


@pytest.fixture
def reported():
    return AllostericDoseObjective(
        "target",
        (3, 10, 1, 2),
        "uM",
        {
            "target": _reported_objective("R2", minimum=60),
            "comparator": _reported_objective("R3", minimum=0, maximum=35),
        },
    )


def test_reports_eligibility_at_each_tested_concentration(reported):
    first = _reported(
        reported.contexts["target"],
        "compound",
        {1: (75, (70, 80)), 2: (70, (65, 80)), 3: (80, (75, 85)), 10: (75, (70, 80))},
    )
    second = _reported(
        reported.contexts["comparator"],
        "compound",
        {2: (32, (27, 37)), 3: (25, (20, 30)), 10: (60, (55, 65))},
    )
    selection = select_allosteric_doses(
        {"compound": {"target": first, "comparator": second}}, objective=reported
    )
    assert selection.selected == ("compound",)
    (candidate,) = selection.candidates
    assert candidate.eligible_concentrations == (3,)
    assert candidate.profiles["comparator"] is second
    qualifies, cross_activity, missing, uncertain = candidate.doses
    assert (qualifies.status, cross_activity.status) == ("meets", "fails")
    assert cross_activity.contexts["comparator"].reason == "outside_required_range"
    assert missing.status == "unresolved"
    assert missing.contexts["comparator"].reason == "missing_concentration"
    assert uncertain.status == "unresolved"
    assert uncertain.contexts["comparator"].reason == "overlaps_required_range"
    assert qualifies.contexts["comparator"].observation is second.responses[3]


def test_incompatible_assay_and_missing_uncertainty_are_retained(reported):
    primary = _reported(reported.contexts["target"], "compound", {3: (80, None)})
    other = _reported(
        reported.contexts["comparator"], "unrelated compound", {3: (25, (20, 30))}
    )
    other = replace(other, concentration_unit="nM")
    report = select_allosteric_doses(
        {
            "compound": {"target": primary, "comparator": other},
            "untested": {},
        },
        objective=reported,
    )
    assert report.selected == ()
    decision, untested = report.candidates
    assert decision.matches["comparator"].mismatches == (
        "intervention",
        "concentration_unit",
    )
    assert decision.doses[0].contexts["comparator"] is None
    assert decision.doses[0].contexts["target"].reason == "missing_bounds"
    assert untested.matches["comparator"].status == "missing"
    assert all(dose.status == "unresolved" for dose in untested.doses)


def _functional_context(target, probe, minimum=None, maximum=None, calibration=None):
    return FunctionalContext(
        FunctionalDesignObjective(
            target,
            "activation",
            "probe",
            "assay",
            "AU",
            "uM",
            tuple(
                FunctionalDesignCriterion("modulation", probe, dose, minimum, maximum)
                for dose in (1, 3)
            ),
        ),
        calibration,
    )


def _functional(context, probe, responses):
    assay = _assay(context.objective, "ligand")
    arms = {(0, 0): 0, (probe, 0): 1}
    for dose, response in responses.items():
        arms[0, dose] = 0
        arms[probe, dose] = response
    return assess_functional_dose_profile(
        assay,
        observations=(
            FunctionalDoseReadout(
                a, b, FunctionalReadout(value, assay.unit, "control", (value, value))
            )
            for (a, b), value in arms.items()
        ),
        dose_pairs=tuple((probe, dose) for dose in responses),
        concentration_unit="uM",
        neutral_margin=0,
    )


def _population(context, compound):
    shift = compare_state_populations(
        context,
        modulator=compound,
        observations=tuple(
            StatePopulation(
                context,
                label,
                ThermodynamicQuantity(value, "dimensionless", (value, value)),
                "control",
            )
            for label, value in ((None, 0.25), (compound, 0.5))
        ),
    )
    return assemble_conformational_design_evidence(shift)


def test_joint_target_and_calibrated_contrast_apply_at_the_declared_dose():
    context = StatePopulationContext(
        "R2", "active", "assigned A", "assay", probe="probe at 1.0 uM"
    )
    state = ConformationalDesignObjective(
        context, (ConformationalDesignCriterion("dimensionless", minimum=0.125),)
    )
    first = _functional_context("R2", 1, minimum=2, calibration="shared")
    second = _functional_context("R3", 2, maximum=1, calibration="shared")
    difference = FunctionalSelectivityCriterion(
        "target", "comparator", 1, 2, 3, minimum=2
    )
    objective = AllostericDoseObjective(
        "target",
        (1, 3),
        "uM",
        {"target": first, "comparator": second},
        (difference,),
        {1: state, 3: state},
    )
    profile = {
        "ligand": {
            "target": _functional(first, 1, {1: 4, 3: 4}),
            "comparator": _functional(second, 2, {1: 1.5, 3: 1.5}),
        }
    }
    conformational = _population(context, "ligand at 3.0 uM")
    report = select_allosteric_doses(
        profile,
        objective=objective,
        target_conformational={"ligand": {3: conformational}},
    )
    (candidate,) = report.candidates
    absent, eligible = candidate.doses
    assert candidate.eligible_concentrations == (3,)
    assert absent.contrasts == ()
    assert absent.joint_target.conformational_match.status == "missing"
    (contrast,) = eligible.contrasts
    assert contrast.change.value == 2.5
    assert eligible.joint_target.conformational.evidence is conformational

    mismatched = select_allosteric_doses(
        profile,
        objective=objective,
        target_conformational={"ligand": {1: conformational}},
    )
    assert mismatched.selected == ()
    assert mismatched.candidates[0].doses[
        0
    ].joint_target.conformational_match.mismatches == ("modulator_exposure",)

    with pytest.raises(ValueError, match="common calibrated response scale"):
        replace(
            objective,
            contexts={
                "target": first,
                "comparator": replace(second, normalization_id="independent"),
            },
        )


def test_an_incomplete_functional_panel_cannot_satisfy_a_contrast():
    first = _functional_context("R2", 1, minimum=2, calibration="shared")
    second = _functional_context("R3", 2, maximum=1, calibration="shared")
    objective = AllostericDoseObjective(
        "target",
        (1, 3),
        "uM",
        {"target": first, "comparator": second},
        (FunctionalSelectivityCriterion("target", "comparator", 1, 2, 3, minimum=2),),
    )
    (candidate,) = select_allosteric_doses(
        {
            "ligand": {
                "target": _functional(first, 1, {1: 4, 3: 4}),
                "comparator": _functional(second, 2, {1: 1.5}),
            }
        },
        objective=objective,
    ).candidates
    missing = candidate.doses[1]
    assert candidate.eligible_concentrations == (1,)
    assert missing.status == "unresolved"
    assert missing.contrasts[0].reason == "missing_dose_pair"
    assert missing.contexts["comparator"].criteria[0].reason == "missing_dose_pair"


def test_mixed_contexts_use_separate_endpoint_scales():
    primary = _functional_context("R2", 1, minimum=2)
    other = _reported_objective("R3", maximum=35)
    objective = AllostericDoseObjective(
        "target", (1, 3), "uM", {"target": primary, "comparator": other}
    )
    (candidate,) = select_allosteric_doses(
        {
            "ligand": {
                "target": _functional(primary, 1, {1: 4, 3: 4}),
                "comparator": _reported(
                    other, "ligand", {1: (25, (20, 30)), 3: (50, (40, 60))}
                ),
            }
        },
        objective=objective,
    ).candidates
    assert candidate.eligible_concentrations == (1,)
    assert candidate.doses[1].status == "fails"


@pytest.mark.parametrize("concentrations", ((0,), (1, 1), (float("inf"),), ()))
def test_grid_must_have_unique_positive_concentrations(reported, concentrations):
    with pytest.raises(ValueError, match="concentration"):
        replace(reported, concentrations=concentrations)


def test_every_required_context_covers_the_objective_grid():
    first = _functional_context("R2", 1, minimum=2)
    other = _reported_objective("R3", maximum=35)
    with pytest.raises(ValueError, match="criteria at every tested concentration"):
        AllostericDoseObjective(
            "target", (1, 3, 4), "uM", {"target": first, "comparator": other}
        )
