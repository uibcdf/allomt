from dataclasses import replace

import pytest

from allomt import (
    FunctionalAssay,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalReadout,
    assess_functional_dose_profile,
    select_functional_candidates,
)

ASSAY = FunctionalAssay(
    "reference construct",
    "signaling response",
    "probe",
    "candidate",
    "matched assay with shared calibrator",
    "% of calibrator",
)
MODULATION = FunctionalDesignCriterion("modulation", 1, 100, minimum=5)
ACTIVATION = FunctionalDesignCriterion("intervention_effect", 1, 100, maximum=10)
OBJECTIVE = FunctionalDesignObjective(
    target=ASSAY.target,
    endpoint=ASSAY.endpoint,
    probe=ASSAY.probe,
    conditions=ASSAY.conditions,
    unit=ASSAY.unit,
    concentration_unit="nM",
    criteria=(MODULATION, ACTIVATION),
)


def _profile(candidate, direct, modulation, *, bounds=True, assay=ASSAY):
    arms = [(0, 0, 0), (1, 0, 20), (0, 100, direct)]
    if modulation is not None:
        arms.append((1, 100, 20 + direct + modulation))
    return assess_functional_dose_profile(
        replace(assay, intervention=candidate, site_id=f"{candidate} site"),
        observations=[
            FunctionalDoseReadout(
                probe,
                intervention,
                FunctionalReadout(
                    value,
                    assay.unit,
                    f"{candidate} measurement at {probe}, {intervention}",
                    (value - 0.25, value + 0.25) if bounds else None,
                ),
            )
            for probe, intervention, value in arms
        ],
        dose_pairs=((1, 100),),
        concentration_unit="nM",
        neutral_margin=0.5,
    )


def test_selection_uses_both_measured_effects_and_retains_their_evidence():
    profiles = {
        "candidate A": _profile("candidate A", 4, 8),
        "candidate B": _profile("candidate B", 15, 8),
        "candidate C": _profile("candidate C", 5, 5),
    }

    result = select_functional_candidates(profiles, objective=OBJECTIVE)

    assert result.selected == ("candidate A",)
    assert [row.status for row in result.decisions] == ["meets", "fails", "unresolved"]
    eligible, rejected, unresolved = result.decisions
    assert eligible.assay.site_id == "candidate A site"
    effect = eligible.criteria[0]
    assert effect.criterion == MODULATION
    assert effect.change.bounds == (7, 9)
    assert effect.comparison is profiles["candidate A"].comparisons[0]
    assert effect.comparison.result.combined.provenance.startswith(
        "candidate A measurement"
    )
    assert [row.status for row in rejected.criteria] == ["meets", "fails"]
    assert rejected.criteria[1].change.bounds == (14.5, 15.5)
    assert rejected.criteria[1].reason == "outside_required_range"
    assert unresolved.criteria[0].reason == "overlaps_required_range"


def test_missing_combination_keeps_independent_activation_evidence():
    profiles = {
        "candidate A": _profile("candidate A", 4, None),
        "candidate B": _profile("candidate B", 15, None),
    }
    result = select_functional_candidates(profiles, objective=OBJECTIVE)

    assert result.selected == ()
    unresolved, rejected = result.decisions
    assert [unresolved.status, rejected.status] == ["unresolved", "fails"]
    for decision in result.decisions:
        modulation, activation = decision.criteria
        assert modulation.reason == "missing_conditions"
        assert modulation.missing_conditions == ("combined",)
        assert modulation.change is None
        assert activation.change is not None
        assert activation.missing_conditions == ()


def test_missing_pair_and_unbounded_value_have_specific_diagnostics():
    profile = _profile("candidate", 4, 15, bounds=False)
    other_dose = replace(MODULATION, intervention_concentration=1000)
    objective = replace(OBJECTIVE, criteria=(MODULATION, other_dose))
    (decision,) = select_functional_candidates(
        {"candidate": profile}, objective=objective
    ).decisions

    assert decision.status == "unresolved"
    unbounded, absent = decision.criteria
    assert unbounded.reason == "missing_bounds"
    assert unbounded.change.value == 15
    assert absent.reason == "missing_dose_pair"
    assert absent.comparison is None


def test_closed_requirement_includes_equal_interval_edges():
    profile = _profile("candidate", 4, 8)
    criterion = replace(MODULATION, minimum=7, maximum=9)
    objective = replace(OBJECTIVE, criteria=(criterion,))

    assert select_functional_candidates(
        {"candidate": profile}, objective=objective
    ).selected == ("candidate",)


def test_upper_threshold_can_select_a_decreased_probe_effect():
    profile = _profile("candidate", 4, -8)
    criterion = replace(MODULATION, minimum=None, maximum=-5)
    objective = replace(OBJECTIVE, criteria=(criterion,))
    assert select_functional_candidates(
        {"candidate": profile}, objective=objective
    ).selected == ("candidate",)
    (positive_requirement,) = select_functional_candidates(
        {"candidate": profile}, objective=OBJECTIVE
    ).decisions
    assert positive_requirement.status == "fails"
    assert positive_requirement.criteria[0].change.bounds == (-9, -7)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("conditions", "separately normalized assay"),
        ("unit", "% of vehicle"),
        ("target", "another construct"),
        ("endpoint", "another assay"),
        ("probe", "another probe"),
    ],
)
def test_selection_rejects_profile_on_different_assay_context(field, value):
    profile = _profile("candidate", 4, 8, assay=replace(ASSAY, **{field: value}))
    with pytest.raises(ValueError, match=f"different assay {field}"):
        select_functional_candidates({"candidate": profile}, objective=OBJECTIVE)


def test_selection_rejects_different_dose_units_and_mislabeled_comparison():
    profile = _profile("candidate", 4, 8)
    with pytest.raises(ValueError, match="different concentration unit"):
        select_functional_candidates(
            {"candidate": replace(profile, concentration_unit="uM")},
            objective=OBJECTIVE,
        )
    wrong = replace(profile.comparisons[0], intervention_concentration=1000)
    with pytest.raises(ValueError, match="assay at dose pair"):
        select_functional_candidates(
            {"candidate": replace(profile, comparisons=(wrong,))}, objective=OBJECTIVE
        )


@pytest.mark.parametrize(
    "changes",
    [
        {"probe_concentration": 0},
        {"minimum": None},
        {"minimum": float("nan")},
        {"maximum": 4},
        {"effect": "affinity"},
    ],
)
def test_invalid_functional_criteria_are_rejected(changes):
    with pytest.raises(ValueError):
        replace(MODULATION, **changes)


def test_repeated_criterion_is_rejected():
    duplicate = replace(MODULATION, minimum=7)
    with pytest.raises(ValueError, match="one criterion per effect and dose pair"):
        replace(OBJECTIVE, criteria=(MODULATION, duplicate))
