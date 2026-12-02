from dataclasses import replace
from statistics import fmean

import pytest

from allomt import (
    FunctionalAssay,
    FunctionalChange,
    FunctionalContext,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalExperiment,
    FunctionalReadout,
    FunctionalSelectivityCriterion,
    assess_functional_modulation,
    assess_paired_functional_dose_profile,
    assess_paired_functional_modulation,
    select_functional_candidates,
    select_functional_candidates_across_contexts,
)

ASSAY = FunctionalAssay(
    "target", "signal", "probe", "candidate", "shared reference", "signal units"
)
PAIR = (1, 100)


def _readings(*values, unit=ASSAY.unit):
    return tuple(
        FunctionalReadout(value, unit, f"analytic observation {index}")
        for index, value in enumerate(values)
    )


def _dose(p, i, *values):
    return [FunctionalDoseReadout(p, i, row) for row in _readings(*values)]


def _objective(assay=ASSAY, *, effect="intervention_at_fixed_probe", minimum=2):
    return FunctionalDesignObjective(
        assay.target,
        assay.endpoint,
        assay.probe,
        assay.conditions,
        assay.unit,
        "nM",
        (FunctionalDesignCriterion(effect, *PAIR, minimum=minimum),),
    )


def _dose_profile(experiments, *, assay=ASSAY, estimate_bounds=None, pairs=(PAIR,)):
    return assess_paired_functional_dose_profile(
        assay,
        experiments=experiments,
        dose_pairs=pairs,
        concentration_unit="nM",
        neutral_margin=1,
        estimate_bounds=estimate_bounds,
    )


def test_effects_average_technical_replicates_and_keep_equal_block_weights():
    experiments = (
        FunctionalExperiment(
            "A", _readings(0), _readings(7, 9), _readings(3), _readings(22)
        ),
        FunctionalExperiment(
            "B",
            _readings(100),
            _readings(110),
            _readings(104),
            _readings(120, 122, 124),
        ),
        FunctionalExperiment("C", _readings(200), _readings(210)),
    )
    supplied = {}

    def bounds(effect, values):
        supplied[effect] = values
        value = fmean(values)
        return value - 0.5, value + 0.5

    result = assess_paired_functional_modulation(
        ASSAY, experiments=experiments, neutral_margin=1, estimate_bounds=bounds
    )

    assert result.experiments == experiments
    assert supplied["modulation"] == (11, 8)
    assert supplied["intervention_at_fixed_probe"] == (14, 12)
    assert supplied["probe_effect"] == (8, 10, 10)
    assert result.modulation == FunctionalChange(9.5, ASSAY.unit, (9, 10))
    assert result.direction == "increased"
    fixed = result.effects["intervention_at_fixed_probe"]
    assert fixed.change == FunctionalChange(13, ASSAY.unit, (12.5, 13.5))
    assert fixed.experiment_values == {"A": 14, "B": 12}
    assert fixed.excluded_experiments == {"C": ("combined",)}
    assert result.effects["modulation"].excluded_experiments == {
        "C": ("intervention_only", "combined")
    }


def test_three_arms_can_select_using_paired_fixed_probe_effect():
    experiments = {
        "A": [
            *_dose(0, 0, 0),
            *_dose(1, 0, 10),
            *_dose(1, 100, 13),
            *_dose(1, 300, 19),
        ],
        "B": [*_dose(0, 0, 50), *_dose(1, 0, 60), *_dose(1, 100, 63)],
    }
    profile = _dose_profile(
        experiments,
        estimate_bounds=lambda _, x: (min(x), max(x)),
        pairs=(PAIR, (1, 300)),
    )
    first, second = profile.comparisons
    assert first.missing_conditions == ("intervention_only",)
    assert second.result.effects["intervention_at_fixed_probe"].experiment_values == {
        "A": 9
    }
    assert second.result.effects["intervention_at_fixed_probe"].change.bounds is None
    assert select_functional_candidates(
        {"candidate": profile}, objective=_objective()
    ).selected == ("candidate",)
    (decision,) = select_functional_candidates(
        {"candidate": profile}, objective=_objective(effect="modulation")
    ).decisions
    assert decision.criteria[0].reason == "missing_conditions"
    assert decision.criteria[0].missing_conditions == ("intervention_only",)


def test_different_experiments_cannot_supply_arms_of_one_contrast():
    experiments = {
        "A": [*_dose(0, 0, 1), *_dose(1, 0, 9), *_dose(0, 100, 4)],
        "B": _dose(1, 100, 18),
    }
    profile = _dose_profile(experiments)
    (decision,) = select_functional_candidates(
        {"candidate": profile}, objective=_objective()
    ).decisions
    assert decision.criteria[0].reason == "missing_paired_experiments"
    assert decision.criteria[0].missing_conditions == ()
    assert profile.comparisons[0].result.direction == "missing_paired_experiments"
    assert profile.comparisons[0].missing_conditions == ()
    assert profile.comparisons[0].result.effects[
        "intervention_at_fixed_probe"
    ].excluded_experiments == {"A": ("combined",), "B": ("probe_only",)}


def test_selectivity_keeps_pairing_diagnostic_when_all_arms_were_seen():
    experiments = {
        "A": [*_dose(0, 0, 1), *_dose(1, 0, 9), *_dose(0, 100, 4)],
        "B": _dose(1, 100, 18),
    }
    comparison = replace(
        ASSAY, conditions="another condition with the same calibration"
    )
    context_objectives = {
        "preferred": FunctionalContext(_objective(effect="modulation"), "reference"),
        "comparison": FunctionalContext(
            _objective(comparison, effect="modulation"), "reference"
        ),
    }
    profiles = {
        "preferred": _dose_profile(experiments),
        "comparison": _dose_profile(experiments, assay=comparison),
    }
    criterion = FunctionalSelectivityCriterion(
        "preferred", "comparison", 1, 1, 100, minimum=2
    )
    (decision,) = select_functional_candidates_across_contexts(
        {"candidate": profiles},
        contexts=context_objectives,
        selectivity_criteria=(criterion,),
    ).decisions
    assert decision.contrasts[0].reason == "missing_paired_experiments"
    assert decision.contrasts[0].missing_conditions == {}


def test_aggregated_readouts_expose_fixed_probe_effect_with_bounds():
    probe = FunctionalReadout(4, ASSAY.unit, "probe", (3, 5))
    combined = FunctionalReadout(7, ASSAY.unit, "combined", (6, 8))
    result = assess_functional_modulation(
        ASSAY,
        basal=None,
        probe_only=probe,
        intervention_only=None,
        combined=combined,
        neutral_margin=1,
    )
    assert result.intervention_at_fixed_probe == FunctionalChange(3, ASSAY.unit, (1, 5))
    assert result.modulation is None


def test_duplicate_experiments_and_mixed_units_are_rejected():
    experiment = FunctionalExperiment("A", basal=_readings(0))
    with pytest.raises(ValueError, match="duplicate experiment ID"):
        assess_paired_functional_modulation(
            ASSAY, experiments=(experiment, experiment), neutral_margin=1
        )
    with pytest.raises(ValueError, match="declared assay unit"):
        assess_paired_functional_modulation(
            ASSAY,
            experiments=(replace(experiment, basal=_readings(0, unit="other")),),
            neutral_margin=1,
        )


def test_paired_bounds_and_technical_inputs_are_validated():
    with pytest.raises(ValueError, match="point readings"):
        FunctionalExperiment(
            "A", basal=(FunctionalReadout(0, ASSAY.unit, "bounded", (-1, 1)),)
        )
    experiments = {
        "A": [*_dose(1, 0, 9), *_dose(1, 100, 12)],
        "B": [*_dose(1, 0, 9), *_dose(1, 100, 12)],
    }
    with pytest.raises(ValueError, match="effect bounds must enclose"):
        _dose_profile(experiments, estimate_bounds=lambda effect, values: (4, 5))
