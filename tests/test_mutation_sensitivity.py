from dataclasses import replace
from pathlib import Path
from runpy import run_path

import pytest

from allomt import (
    FunctionalAssay,
    FunctionalChange,
    FunctionalReadout,
    ProbeCapacityCheck,
    ResidueIdentity,
    ResidueSubstitution,
    VariantInterventionResponse,
    assess_mutation_sensitivity,
)

ASSAY = FunctionalAssay(
    "reference",
    "probe pEC50",
    "probe series",
    "PAM at 1 micromolar",
    "matched reporter, curve definition and normalization",
    "dimensionless",
    "site A",
)
SUBSTITUTION = ResidueSubstitution(ResidueIdentity("A", "23", "LEU"), "ALA")


def _readout(value, *, room=0.03125, unit=ASSAY.unit):
    return FunctionalReadout(
        value,
        unit,
        "analytic control",
        None if room is None else (value - room, value + room),
    )


def _pair(orientation):
    reference = VariantInterventionResponse(
        ASSAY.target, ASSAY, _readout(3), _readout(3 + orientation)
    )
    variant = VariantInterventionResponse(
        ASSAY.target,
        replace(ASSAY, target="variant"),
        _readout(3.0625),
        _readout(3.0625 + orientation * 0.25),
        (SUBSTITUTION,),
    )
    return reference, variant


def _assess(reference, variant, **kwargs):
    settings = {
        "expected_direction": "increase",
        "minimum_reference_effect": 0.25,
        "minimum_loss": 0.5,
        "probe_tolerance": 0.125,
    }
    return assess_mutation_sensitivity(reference, variant, **(settings | kwargs))


@pytest.mark.parametrize(("direction", "sign"), [("increase", 1), ("decrease", -1)])
def test_loss_is_oriented_with_an_exact_matched_probe_control(direction, sign):
    reference, variant = _pair(sign)
    result = _assess(reference, variant, expected_direction=direction)
    assert (
        result.status
        == result.reference_requirement
        == result.loss_requirement
        == "met"
    )
    assert result.probe_requirement == "met"
    assert result.reference_effect.value == sign
    assert result.variant_effect.value == 0.25 * sign
    assert result.probe_change == FunctionalChange(0.0625, "dimensionless", (0, 0.125))
    assert result.response_loss == FunctionalChange(
        0.75, "dimensionless", (0.625, 0.875)
    )
    assert result.reference is reference and result.variant is variant


def test_reference_effect_and_direct_probe_change_each_guard_the_call():
    reference, variant = _pair(1)
    shifted = replace(variant, probe_only=_readout(2), with_intervention=_readout(2.25))
    result = _assess(reference, shifted)
    assert result.loss_requirement == "met"
    assert result.status == result.probe_requirement == "failed"
    weak_reference = replace(reference, with_intervention=_readout(3))
    without_reference_activity = _assess(weak_reference, variant)
    assert (
        without_reference_activity.status
        == without_reference_activity.reference_requirement
        == "failed"
    )


def test_loss_bound_touching_a_strict_minimum_and_missing_bounds_are_distinct():
    reference, variant = _pair(1)
    at_margin = _assess(reference, variant, minimum_loss=0.625)
    assert at_margin.status == at_margin.loss_requirement == "unresolved"
    proven_too_small = _assess(reference, variant, minimum_loss=0.875)
    assert proven_too_small.status == proven_too_small.loss_requirement == "failed"
    missing = _assess(reference, replace(variant, with_intervention=None))
    assert missing.status == "unresolved"
    assert missing.response_loss is missing.variant_effect is None
    assert missing.probe_requirement == "met"
    point = _assess(
        reference, replace(variant, with_intervention=_readout(3.3125, room=None))
    )
    assert point.status == "unresolved"
    assert point.response_loss == FunctionalChange(0.75, "dimensionless", None)


def test_capacity_compares_the_same_context_on_an_independent_scale():
    reference, variant = _pair(1)
    assay = replace(variant.assay, endpoint="maximum relative to WT", unit="percent")
    capacity = ProbeCapacityCheck(assay, 70, _readout(80, room=10, unit=assay.unit))
    result = _assess(reference, variant, probe_capacity=capacity)
    assert result.status == result.capacity_requirement == "met"
    assert result.probe_capacity is capacity
    uncertain = _assess(
        reference, variant, probe_capacity=replace(capacity, minimum=75)
    )
    assert uncertain.status == uncertain.capacity_requirement == "unresolved"
    low = _assess(reference, variant, probe_capacity=replace(capacity, minimum=95))
    assert low.status == low.capacity_requirement == "failed"
    absent = _assess(
        reference, variant, probe_capacity=replace(capacity, probe_only=None)
    )
    assert absent.status == absent.capacity_requirement == "unresolved"
    wrong_construct = replace(
        capacity, assay=replace(assay, target="different variant")
    )
    with pytest.raises(ValueError, match="same assay context"):
        _assess(reference, variant, probe_capacity=wrong_construct)
    with pytest.raises(ValueError, match="declared assay unit"):
        replace(capacity, probe_only=_readout(0.8))


@pytest.mark.parametrize(
    "changes",
    [
        {"conditions": "different normalization"},
        {"probe": "different dose range"},
        {"intervention": "PAM at 2 micromolar"},
        {"site_id": "another site"},
        {"endpoint": "pEC50 referenced to millimolar"},
    ],
)
def test_incompatible_assays_stop_the_variant_comparison(changes):
    reference, variant = _pair(1)
    with pytest.raises(ValueError, match="same endpoint, probe, intervention"):
        _assess(reference, replace(variant, assay=replace(variant.assay, **changes)))


def test_casr_replay_cases_separate_ligand_sensitivity_and_probe_function():
    script = (
        Path(__file__).resolve().parents[1]
        / "examples/replay_casr_mutation_sensitivity.py"
    )
    report = run_path(str(script))["run"]()
    assert report["status_counts"] == {"met": 2, "failed": 6, "unresolved": 2}
    cases = {
        (case["variant"]["assay"]["target"], case["exposure_id"]): case
        for case in report["cases"]
    }
    pam = cases["HA-E837A", "with_r568"]
    nam = cases["HA-E837A", "with_2143"]
    assert pam["status"] == nam["status"] == "met"
    assert pam["response_loss"]["bounds"] == pytest.approx((0.39, 0.53))
    assert nam["response_loss"]["bounds"] == pytest.approx((0.35, 0.45))
    shifted = cases["HA-F684A", "with_2143"]
    assert shifted["loss_requirement"] == "met"
    assert shifted["status"] == shifted["probe_requirement"] == "failed"
    capacity = cases["HA-I841A", "with_r568"]
    assert capacity["capacity_requirement"] == "unresolved"
    assert capacity["status"] == "unresolved"
    masked = report["controls"]["withheld_modulated_potency"]
    assert masked["loss_requirement"] == "unresolved"
    assert masked["probe_requirement"] == masked["capacity_requirement"] == "met"
    assert report["controls"]["unconfirmed_capacity"]["status"] == "unresolved"
