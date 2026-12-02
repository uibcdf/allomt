from dataclasses import replace

import pytest

from allomt import (
    FunctionalAssay,
    FunctionalChange,
    FunctionalDoseReadout,
    FunctionalReadout,
    FunctionalVariant,
    ResidueIdentity,
    ResidueSubstitution,
    assess_functional_dose_profile,
    compare_mutation_modulation,
)

ASSAY = FunctionalAssay(
    "reference construct",
    "signaling response",
    "probe",
    "modulator",
    "matched endpoint and shared calibrator",
    "% of calibrator",
    "allosteric site",
)
DOSE_PAIRS = ((10, 100), (1, 1000), (1, 100), (10, 1000))


def _readout(probe, intervention, value):
    return FunctionalDoseReadout(
        probe,
        intervention,
        FunctionalReadout(
            value,
            ASSAY.unit,
            f"analytic {probe}, {intervention}",
            (value - 0.125, value + 0.125),
        ),
    )


@pytest.fixture
def observations():
    return [
        _readout(0, 0, 1),
        _readout(1, 0, 4),
        _readout(10, 0, 9),
        _readout(0, 100, 11),
        _readout(0, 1000, 21),
        _readout(1, 100, 17),
        _readout(1, 1000, 24),
        _readout(10, 100, 16),
    ]


def _profile(observations, *, assay=ASSAY, dose_pairs=DOSE_PAIRS):
    return assess_functional_dose_profile(
        assay,
        observations=observations,
        dose_pairs=dose_pairs,
        concentration_unit="nM",
        neutral_margin=0.5,
    )


def test_profile_reuses_exact_controls_and_preserves_request_order(observations):
    profile = _profile(reversed(observations))
    assert profile.assay == ASSAY
    assert profile.concentration_unit == "nM"
    assert [
        (point.probe_concentration, point.intervention_concentration)
        for point in profile.comparisons
    ] == list(DOSE_PAIRS)
    negative, neutral, positive, missing = profile.comparisons
    assert negative.result.modulation == FunctionalChange(-3, ASSAY.unit, (-3.5, -2.5))
    assert [point.result.direction for point in profile.comparisons] == [
        "decreased",
        "within_margin",
        "increased",
        "missing_conditions",
    ]
    assert negative.result.intervention_only is positive.result.intervention_only
    assert neutral.result.probe_only is positive.result.probe_only
    assert positive.result.assay.probe == "probe at 1.0 nM"
    assert positive.result.assay.intervention == "modulator at 100.0 nM"
    assert positive.result.assay.site_id == ASSAY.site_id
    assert missing.missing_conditions == ("combined",)
    assert missing.result.probe_effect.value == 8


def test_removing_shared_control_only_affects_matching_pairs(observations):
    complete = _profile(observations).comparisons
    del observations[3]
    incomplete = _profile(observations).comparisons
    assert incomplete[1] == complete[1]
    assert incomplete[3] == complete[3]
    for index in (0, 2):
        point = incomplete[index]
        assert point.missing_conditions == ("intervention_only",)
        assert point.result.direction == "missing_conditions"
        assert point.result.modulation is None
        assert point.result.probe_effect == complete[index].result.probe_effect


def test_profile_rejects_duplicate_observations_and_mixed_normalization(observations):
    with pytest.raises(ValueError, match="multiple readouts"):
        _profile([*observations, observations[0]])
    readout = _readout(5, 200, 10)
    other_scale = replace(
        readout, readout=replace(readout.readout, unit="% of vehicle")
    )
    with pytest.raises(ValueError, match="declared assay unit"):
        _profile([*observations, other_scale])


@pytest.mark.parametrize(
    "dose_pairs",
    [(), ((0, 100),), ((1, -100),), ((1, float("nan")),), ((1, 100), (1.0, 100.0))],
)
def test_profile_rejects_invalid_or_duplicate_requested_pairs(observations, dose_pairs):
    with pytest.raises(ValueError):
        _profile(observations, dose_pairs=dose_pairs)


def test_profile_composes_with_matched_mutation_comparison(observations):
    reference = _profile(observations).comparisons[2]
    observations[5] = _readout(1, 100, 14)
    variant_assay = replace(ASSAY, target="observed variant")
    variant = _profile(observations, assay=variant_assay)
    substitution = ResidueSubstitution(ResidueIdentity("A", "12", "SER"), "ALA")
    wt = FunctionalVariant(ASSAY.target, reference.result)
    mutant = FunctionalVariant(
        ASSAY.target, variant.comparisons[2].result, (substitution,)
    )
    comparison = compare_mutation_modulation(wt, mutant, neutral_margin=0.5)
    assert comparison.modulation_change == FunctionalChange(-3, ASSAY.unit, (-4, -2))
    assert comparison.modulation_direction == "decreased"
    assert comparison.probe_direction == "within_margin"

    wrong_dose = replace(mutant, modulation=variant.comparisons[1].result)
    with pytest.raises(ValueError, match="same endpoint, probe, intervention"):
        compare_mutation_modulation(wt, wrong_dose, neutral_margin=0.5)
