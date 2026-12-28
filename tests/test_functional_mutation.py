from dataclasses import replace
from pathlib import Path
from runpy import run_path

import pytest

from allomt import (
    FunctionalAssay,
    FunctionalChange,
    FunctionalReadout,
    FunctionalVariant,
    MechanismResidue,
    MutationMechanismHypothesis,
    ResidueIdentity,
    ResidueSubstitution,
    assess_functional_modulation,
    assess_mutation_epistasis,
    assess_mutation_rescue,
    compare_mutation_modulation,
)

FIRST = ResidueSubstitution(ResidueIdentity("A", "10A", "SER"), "ALA")
SECOND = ResidueSubstitution(ResidueIdentity("B", "10", "ASP"), "ASN")
READOUT = FunctionalAssay(
    "reference construct",
    "normalized response",
    "fixed probe at level A",
    "intervention at level B",
    "matched assay",
    "dimensionless",
    "candidate site",
)


def _variant(construct, substitutions, contrast, *, offset=0, bounds=True):
    def observation(value):
        if value is None:
            return None
        value += offset
        limits = (value - 0.03125, value + 0.03125) if bounds else None
        return FunctionalReadout(value, READOUT.unit, f"analytic {construct}", limits)

    profile = assess_functional_modulation(
        replace(READOUT, target=construct),
        basal=observation(1),
        probe_only=observation(4),
        intervention_only=observation(11),
        combined=observation(None if contrast is None else 14 + contrast),
        neutral_margin=0.5,
    )
    return FunctionalVariant(READOUT.target, profile, substitutions)


@pytest.fixture
def cycle():
    return (
        _variant(READOUT.target, (), 4),
        _variant("first", (FIRST,), 0),
        _variant("second", (SECOND,), 3, offset=2),
        _variant("double", (SECOND, FIRST), 4),
    )


def test_mutant_loses_modulation_with_basal_and_probe_effect_preserved(cycle):
    reference, first, second, _ = cycle
    lost = compare_mutation_modulation(
        reference, first, neutral_margin=0.5, desired_change="increase"
    )
    assert lost.modulation_change == FunctionalChange(
        -4, "dimensionless", (-4.25, -3.75)
    )
    assert lost.modulation_direction == "decreased"
    assert lost.goal_alignment == "away_from_goal"
    assert lost.basal_direction == lost.probe_direction == "within_margin"
    assert lost.variant.modulation.combined.provenance == "analytic first"

    context = compare_mutation_modulation(
        reference, second, neutral_margin=0.5, desired_change="decrease"
    )
    assert context.goal_alignment == "toward_goal"
    assert context.basal_change.value == 2
    assert context.basal_direction == "increased"
    assert context.probe_direction == "within_margin"


def test_epistasis_uses_each_construct_once_and_observes_both_addition_edges(cycle):
    result = assess_mutation_epistasis(*cycle, neutral_margin=0.5)
    assert result.additive_modulation == FunctionalChange(
        -1, "dimensionless", (-1.375, -0.625)
    )
    assert result.epistasis == FunctionalChange(5, "dimensionless", (4.5, 5.5))
    assert result.epistasis_direction == "increased"
    assert result.attribution["references"][0]["doi"] == "10.1371/journal.pcbi.1004771"
    assert result.double_effect.modulation_direction == "within_margin"
    assert result.add_first_to_second.value == 1
    assert result.add_second_to_first.value == 4
    assert (
        assess_mutation_epistasis(
            cycle[0], cycle[2], cycle[1], cycle[3], neutral_margin=0.5
        ).epistasis
        == result.epistasis
    )


def test_missing_and_unbounded_observations_retain_available_comparisons(cycle):
    missing_double = _variant("double", (FIRST, SECOND), None)
    result = assess_mutation_epistasis(*cycle[:3], missing_double, neutral_margin=0.5)
    assert result.additive_modulation.value == -1
    assert result.first_effect.modulation_direction == "decreased"
    assert result.double_effect.basal_direction == "within_margin"
    assert result.epistasis is None
    assert result.epistasis_direction == "missing_conditions"
    assert result.attribution["operation"] == "allomt.assess_mutation_epistasis"
    assert result.add_first_to_second is None

    unbounded = _variant("first", (FIRST,), 0, bounds=False)
    change = compare_mutation_modulation(
        cycle[0], unbounded, neutral_margin=0.5, desired_change="decrease"
    )
    assert change.modulation_change.value == -4
    assert change.modulation_change.bounds is None
    assert change.goal_alignment == "unresolved"


def test_cycle_requires_identical_assay_conditions_and_exact_substitutions(cycle):
    reference, first, second, double = cycle
    changed_probe = replace(
        first,
        modulation=replace(
            first.modulation,
            assay=replace(first.modulation.assay, probe="different level"),
        ),
    )
    with pytest.raises(ValueError, match="same endpoint, probe"):
        compare_mutation_modulation(reference, changed_probe, neutral_margin=0.5)

    changed_residue = replace(
        double, substitutions=(FIRST, replace(SECOND, replacement="GLN"))
    )
    with pytest.raises(ValueError, match="exact double"):
        assess_mutation_epistasis(
            reference, first, second, changed_residue, neutral_margin=0.5
        )
    with pytest.raises(ValueError, match="one substitution per position"):
        replace(first, substitutions=(FIRST, replace(FIRST, replacement="THR")))


def test_hypothesis_links_exact_construct_site_and_reference_residue(cycle):
    evidence = MechanismResidue(3, FIRST.residue, ("site_source",), 0.03)
    hypothesis = MutationMechanismHypothesis(
        READOUT.site_id,
        READOUT.target,
        "prepared receptor identity",
        "A+B",
        2,
        "declared state",
        (evidence,),
        (5,),
    )
    result = assess_mutation_epistasis(
        *cycle, neutral_margin=0.5, hypothesis=hypothesis
    )
    first = result.first_effect.substitutions[0]
    assert first.substitution == FIRST
    assert first.mechanism_residue is evidence
    assert result.second_effect.substitutions[0].mechanism_residue is None
    assert result.double_effect.hypothesis is hypothesis
    assert result.double_effect.hypothesis.unmapped_groups == (5,)
    with pytest.raises(ValueError, match="same site"):
        compare_mutation_modulation(
            cycle[0],
            cycle[1],
            neutral_margin=0.5,
            hypothesis=replace(hypothesis, site_id="another site"),
        )
    with pytest.raises(ValueError, match="same reference construct"):
        compare_mutation_modulation(
            cycle[0],
            cycle[1],
            neutral_margin=0.5,
            hypothesis=replace(hypothesis, reference_construct="other protein"),
        )
    wrong = replace(FIRST, residue=replace(FIRST.residue, residue_name="THR"))
    with pytest.raises(
        ValueError, match="same reference residue|agree on the reference residue"
    ):
        compare_mutation_modulation(
            cycle[0],
            replace(cycle[1], substitutions=(wrong,)),
            neutral_margin=0.5,
            hypothesis=hypothesis,
        )


@pytest.mark.parametrize(
    ("double_response", "status"),
    [
        (4, "restored"),
        (2, "partial"),
        (5, "overcorrected"),
        (0, "no_improvement"),
        (3.5, "unresolved"),
        (None, "unresolved"),
    ],
)
def test_rescue_requires_both_improvement_and_reference_agreement(
    cycle, double_response, status
):
    double = _variant("double", (FIRST, SECOND), double_response)
    result = assess_mutation_rescue(
        *cycle[:3],
        double,
        desired_change="increase",
        reference_tolerance=0.5,
        minimum_improvement=0.25,
        probe_only_tolerance=0.5,
    )
    assert result.status == status
    assert result.probe_only_requirement == "met"
    assert result.affected_vs_reference == FunctionalChange(
        -4, "dimensionless", (-4.25, -3.75)
    )
    assert (
        result.epistasis
        == assess_mutation_epistasis(*cycle[:3], double, neutral_margin=0.5).epistasis
    )


def test_decreasing_response_can_rescue_an_excess_with_changed_probe_only(cycle):
    reference, _, suppressor, _ = cycle
    result = assess_mutation_rescue(
        reference,
        _variant("first", (FIRST,), 7),
        suppressor,
        _variant("double", (FIRST, SECOND), 4, offset=2),
        desired_change="decrease",
        reference_tolerance=0.5,
        probe_only_tolerance=0.25,
    )
    assert result.status == "restored"
    assert result.improvement.value == -3
    assert result.probe_only_requirement == "failed"
    assert result.probe_only_change.value == 2


def test_positive_epistasis_can_occur_without_a_deficient_single(cycle):
    reference, _, suppressor, double = cycle
    result = assess_mutation_rescue(
        reference,
        _variant("first", (FIRST,), 4),
        suppressor,
        double,
        desired_change="increase",
        reference_tolerance=0.5,
    )
    assert result.epistasis.bounds[0] > 0
    assert result.status == "no_deficit"
    assert result.probe_only_requirement is None


def test_fixed_probe_rescue_uses_two_arms_and_keeps_a_missing_single(cycle):
    samples = tuple(
        replace(
            item,
            modulation=assess_functional_modulation(
                item.modulation.assay,
                basal=None,
                probe_only=item.modulation.probe_only,
                intervention_only=None,
                combined=None if index == 2 else item.modulation.combined,
                neutral_margin=0.5,
            ),
        )
        for index, item in enumerate(cycle)
    )
    options = dict(desired_change="increase", reference_tolerance=0.5)
    result = assess_mutation_rescue(
        *samples, response="intervention_at_fixed_probe", **options
    )
    assert result.status == "restored"
    assert result.improvement == FunctionalChange(4, "dimensionless", (3.875, 4.125))
    assert result.epistasis is None
    assert result.suppressor.modulation.combined is None
    assert result.attribution == {}
    assert assess_mutation_rescue(*samples, **options).status == "unresolved"

    different_level = replace(
        samples[-1],
        modulation=replace(
            samples[-1].modulation,
            assay=replace(samples[-1].modulation.assay, intervention="different dose"),
        ),
    )
    with pytest.raises(ValueError, match="same endpoint, probe, intervention"):
        assess_mutation_rescue(*samples[:3], different_level, **options)


def test_unbounded_point_improvement_leaves_rescue_undecided(cycle):
    result = assess_mutation_rescue(
        *cycle[:3],
        _variant("double", (FIRST, SECOND), 4, bounds=False),
        desired_change="increase",
        reference_tolerance=0.5,
        probe_only_tolerance=0.5,
    )
    assert result.improvement == FunctionalChange(4, "dimensionless", None)
    assert result.status == result.probe_only_requirement == "unresolved"


def test_laci_replay_separates_positive_epistasis_and_functional_rescue():
    script = (
        Path(__file__).resolve().parents[1] / "examples/replay_laci_mutation_rescue.py"
    )
    report = run_path(str(script))["run"]()
    assert report["status_counts"] == {
        "no_deficit": 9,
        "no_improvement": 4,
        "unresolved": 5,
    }
    (case,) = (
        row
        for row in report["cases"]
        if row["concentration"] == 1000 and row["constructs"]["double"] == "Y20I-Q294V"
    )
    assert case["epistasis"]["bounds"][0] == pytest.approx(0.138293454)
    assert case["status"] == "unresolved"
    assert case["probe_only_requirement"] == "failed"
    masked = report["controls"]
    assert masked["withheld-suppressor-alone"]["status"] == "no_improvement"
    assert masked["withheld-suppressor-alone"]["epistasis"] is None
    assert masked["withheld-double"]["status"] == "unresolved"
    assert masked["withheld-double"]["probe_only_requirement"] == "met"
    for row in report["cases"]:
        assert [item["doi"] for item in row["attribution"]["references"]] == [
            "10.1371/journal.pcbi.1004771",
            "10.1073/pnas.1907869116",
        ]
    for row in masked.values():
        assert [use["roles"] for use in row["attribution"]["uses"]] == [["data_source"]]
