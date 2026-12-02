from dataclasses import replace

import pytest

from allomt import (
    FunctionalAssay,
    FunctionalChange,
    FunctionalContext,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalReadout,
    FunctionalSelectivityCriterion,
    assess_functional_dose_profile,
    select_functional_candidates_across_contexts,
)


def _context(label, probe_dose, threshold, *, unit="% of shared calibrator"):
    return FunctionalContext(
        FunctionalDesignObjective(
            target="target",
            endpoint="signaling",
            probe=label,
            conditions=f"{label} under declared calibration",
            unit=unit,
            concentration_unit="nM",
            criteria=(
                FunctionalDesignCriterion("modulation", probe_dose, 100, **threshold),
            ),
        ),
        normalization_id="shared assay calibrator",
    )


PREFERRED = _context("preferred probe", 1, {"minimum": 5})
COMPARISON = _context("comparison probe", 10, {"minimum": -3, "maximum": 3})
CONTEXTS = {"preferred": PREFERRED, "comparison": COMPARISON}
GAP = FunctionalSelectivityCriterion("preferred", "comparison", 1, 10, 100, minimum=8)


def _profile(context, modulation, *, candidate="modulator", bounded=True):
    objective = context.objective
    criterion = objective.criteria[0]
    probe, dose = criterion.probe_concentration, criterion.intervention_concentration
    conditions = [(0, 0, 0), (probe, 0, 20), (0, dose, 2)]
    if modulation is not None:
        conditions.append((probe, dose, 22 + modulation))
    return assess_functional_dose_profile(
        FunctionalAssay(
            target=objective.target,
            endpoint=objective.endpoint,
            probe=objective.probe,
            intervention=candidate,
            conditions=objective.conditions,
            unit=objective.unit,
            site_id=f"site with {objective.probe}",
        ),
        observations=[
            FunctionalDoseReadout(
                probe_level,
                intervention_level,
                FunctionalReadout(
                    value,
                    objective.unit,
                    f"analytic {objective.probe} at {probe_level}, {intervention_level}",
                    (value - 0.125, value + 0.125) if bounded else None,
                ),
            )
            for probe_level, intervention_level, value in conditions
        ],
        dose_pairs=((probe, dose),),
        concentration_unit=objective.concentration_unit,
        neutral_margin=0.5,
    )


def _profiles(preferred, comparison):
    return {
        "preferred": _profile(PREFERRED, preferred),
        "comparison": _profile(COMPARISON, comparison),
    }


def test_context_requirements_can_use_different_scales():
    comparison = FunctionalContext(
        replace(
            COMPARISON.objective, unit="response units", endpoint="another endpoint"
        ),
        normalization_id="another scale",
    )
    candidates = {
        "meets": {
            "preferred": _profile(PREFERRED, 9),
            "comparison": _profile(comparison, 0),
        },
        "fails": {
            "preferred": _profile(PREFERRED, 9),
            "comparison": _profile(comparison, 7),
        },
        "missing": {"preferred": _profile(PREFERRED, 9)},
        "fails_with_missing": {"preferred": _profile(PREFERRED, 1)},
    }
    selection = select_functional_candidates_across_contexts(
        candidates, contexts={"preferred": PREFERRED, "comparison": comparison}
    )

    assert selection.selected == ("meets",)
    meets, fails, missing, fails_with_missing = selection.decisions
    assert meets.contexts["comparison"].criteria[0].change.unit == "response units"
    assert meets.contexts["preferred"].assay.site_id == "site with preferred probe"
    assert meets.contrasts == ()
    assert fails.status == fails_with_missing.status == "fails"
    assert missing.status == "unresolved"
    assert (
        missing.missing_contexts
        == fails_with_missing.missing_contexts
        == ("comparison",)
    )
    assert missing.contexts["comparison"] is None


def test_shared_scale_contrast_can_decide_when_both_context_criteria_meet():
    candidates = {
        "select": _profiles(12, 1),
        "reject": _profiles(7, 2),
        "overlap": _profiles(10, 2),
    }
    selection = select_functional_candidates_across_contexts(
        candidates, contexts=CONTEXTS, selectivity_criteria=(GAP,)
    )
    assert selection.selected == ("select",)
    selected, rejected, unresolved = selection.decisions
    contrast = selected.contrasts[0]
    assert contrast.change == FunctionalChange(11, PREFERRED.objective.unit, (10, 12))
    assert contrast.preferred is candidates["select"]["preferred"].comparisons[0]
    assert contrast.comparison is candidates["select"]["comparison"].comparisons[0]
    assert rejected.status == "fails"
    assert all(row.status == "meets" for row in rejected.contexts.values())
    assert unresolved.status == "unresolved"
    assert unresolved.contrasts[0].reason == "overlaps_required_range"


def test_contrast_retains_missing_context_pair_observation_and_bounds():
    future_dose = replace(GAP, intervention_concentration=1000)
    candidates = {
        "profile missing": {"preferred": _profile(PREFERRED, 9)},
        "readout missing": _profiles(9, None),
        "bounds missing": {
            **_profiles(9, 1),
            "comparison": _profile(COMPARISON, 1, bounded=False),
        },
    }
    selection = select_functional_candidates_across_contexts(
        candidates, contexts=CONTEXTS, selectivity_criteria=(GAP, future_dose)
    )
    missing, incomplete, unbounded = selection.decisions
    assert missing.contrasts[0].reason == "missing_context"
    assert missing.contrasts[0].preferred is not None
    assert incomplete.contrasts[0].reason == "missing_conditions"
    assert incomplete.contrasts[0].missing_conditions == {"comparison": ("combined",)}
    assert incomplete.contrasts[1].reason == "missing_dose_pair"
    assert unbounded.contrasts[0].reason == "missing_bounds"
    assert unbounded.contrasts[0].change == FunctionalChange(
        8, PREFERRED.objective.unit, None
    )
    assert selection.selected == ()


@pytest.mark.parametrize("identifier", [None, "another response reference"])
def test_contrast_rejects_unspecified_or_different_calibrations(identifier):
    comparison = replace(COMPARISON, normalization_id=identifier)
    with pytest.raises(ValueError, match="common calibrated response scale"):
        select_functional_candidates_across_contexts(
            {},
            contexts={**CONTEXTS, "comparison": comparison},
            selectivity_criteria=(GAP,),
        )


@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("endpoint", "other", "common calibrated response scale"),
        ("unit", "% of another reference", "common calibrated response scale"),
        ("concentration_unit", "uM", "common concentration unit"),
    ],
)
def test_contrast_rejects_different_endpoints_or_units(field, value, message):
    comparison = replace(
        COMPARISON, objective=replace(COMPARISON.objective, **{field: value})
    )
    with pytest.raises(ValueError, match=message):
        select_functional_candidates_across_contexts(
            {},
            contexts={**CONTEXTS, "comparison": comparison},
            selectivity_criteria=(GAP,),
        )


def test_profiles_validate_context_names_and_common_intervention():
    with pytest.raises(ValueError, match="undeclared context"):
        select_functional_candidates_across_contexts(
            {"candidate": {"typo": _profile(PREFERRED, 12)}}, contexts=CONTEXTS
        )
    profiles = _profiles(12, 1)
    profiles["comparison"] = _profile(COMPARISON, 1, candidate="another intervention")
    with pytest.raises(ValueError, match="same intervention across contexts"):
        select_functional_candidates_across_contexts(
            {"candidate": profiles}, contexts=CONTEXTS
        )
