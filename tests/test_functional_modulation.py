from dataclasses import replace

import pytest

from allomt import (
    FunctionalAssay,
    FunctionalChange,
    FunctionalReadout,
    assess_functional_modulation,
)


@pytest.fixture
def comparison():
    assay = FunctionalAssay(
        target="reference construct",
        endpoint="normalized signaling response",
        probe="reference probe at level A",
        intervention="candidate at level B",
        conditions="matched assay plate",
        unit="dimensionless",
        site_id="candidate pocket",
    )

    def readout(condition, value, half_width=0.125):
        return FunctionalReadout(
            value,
            assay.unit,
            f"analytic control, {condition}",
            (value - half_width, value + half_width),
        )

    return assay, readout


@pytest.mark.parametrize(
    ("combined", "value", "direction"),
    [
        (17, 3, "increased"),
        (12, -2, "decreased"),
        (14, 0, "within_margin"),
        (14.75, 0.75, "unresolved"),
    ],
)
def test_probe_modulation_accounts_for_intervention_alone(
    comparison, combined, value, direction
):
    assay, readout = comparison
    result = assess_functional_modulation(
        assay,
        basal=readout("basal", 1),
        probe_only=readout("probe alone", 4),
        intervention_only=readout("intervention alone", 11),
        combined=readout("combined", combined),
        neutral_margin=0.5,
    )

    assert result.assay == assay
    assert result.probe_effect == FunctionalChange(3.0, assay.unit, (2.75, 3.25))
    assert result.intervention_effect.value == 10.0
    assert result.probe_effect_with_intervention.value == combined - 11
    assert result.modulation == FunctionalChange(
        value, assay.unit, (value - 0.5, value + 0.5)
    )
    assert result.direction == direction
    assert result.combined.provenance == "analytic control, combined"


def test_missing_conditions_and_point_estimates_have_distinct_outcomes(comparison):
    assay, readout = comparison
    inputs = {
        "basal": readout("basal", 1),
        "probe_only": readout("probe alone", 4),
        "intervention_only": readout("intervention alone", 11),
        "combined": None,
        "neutral_margin": 0.5,
    }
    incomplete = assess_functional_modulation(assay, **inputs)
    assert incomplete.modulation is None
    assert incomplete.intervention_effect.value == 10.0
    assert incomplete.direction == "missing_conditions"

    inputs["combined"] = replace(readout("combined", 17), bounds=None)
    without_bounds = assess_functional_modulation(assay, **inputs)
    assert without_bounds.modulation == FunctionalChange(3.0, assay.unit, None)
    assert without_bounds.direction == "unresolved"


def test_functional_contrast_rejects_mixed_units(comparison):
    assay, readout = comparison
    with pytest.raises(ValueError, match="declared assay unit"):
        assess_functional_modulation(
            assay,
            basal=replace(readout("basal", 1), unit="percent"),
            probe_only=readout("probe alone", 4),
            intervention_only=readout("intervention alone", 11),
            combined=readout("combined", 17),
            neutral_margin=0.5,
        )


def test_functional_readout_rejects_bounds_excluding_value():
    with pytest.raises(ValueError, match="bounds must enclose"):
        FunctionalReadout(1.0, "dimensionless", "control", (2.0, 3.0))
