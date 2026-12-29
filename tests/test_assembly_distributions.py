from dataclasses import replace
from pathlib import Path
from runpy import run_path

import pytest

from allomt import (
    AssemblyDistribution,
    AssemblyDistributionContext,
    AssemblyFraction,
    AssemblyState,
    FunctionalChange,
    ThermodynamicQuantity,
    compare_assembly_distributions,
    compare_assembly_responses,
)

STATES = (
    AssemblyState("free", (("target", 1),)),
    AssemblyState("bound", (("target", 1), ("partner", 1))),
)
CONTEXT = AssemblyDistributionContext(
    "target and partner",
    STATES,
    "fixed preparation and total concentrations",
    "subunit_fraction",
    "fraction of all target subunits",
)
ADDED = "ligand at 2 micromolar"
BACKGROUND = "other ligand at 1 micromolar"


def _fraction(assembly, value, bounds):
    return AssemblyFraction(
        assembly, ThermodynamicQuantity(value, "dimensionless", bounds)
    )


def _distribution(exposures, bound, *, margin=0.03125):
    free = 1 - bound
    return AssemblyDistribution(
        CONTEXT,
        exposures,
        (
            _fraction("free", free, (free - margin, free + margin)),
            _fraction("bound", bound, (bound - margin, bound + margin)),
        ),
        "analytic source",
    )


def test_distribution_uses_each_fraction_and_retains_the_denominator():
    reference = _distribution((), 0.25)
    treated = _distribution((ADDED,), 0.75)
    report = compare_assembly_distributions(reference, treated, neutral_margin=0.125)
    assert report.reference is reference and report.treated is treated
    assert report.reference.context.basis == "subunit_fraction"
    assert report.shifts[0].direction == "decreased"
    assert report.shifts[1].direction == "increased"
    assert report.shifts[1].change == FunctionalChange(
        0.5, "dimensionless", (0.4375, 0.5625)
    )
    assert report.total_variation == ThermodynamicQuantity(
        0.5, "dimensionless", (0.4375, 0.5625)
    )


def test_missing_fraction_distinguishes_explicit_zero_and_withholds_total_variation():
    reference = AssemblyDistribution(
        CONTEXT, (), (_fraction("free", 1, (1, 1)),), "partial"
    )
    complete = replace(
        reference, fractions=(*reference.fractions, _fraction("bound", 0, (0, 0)))
    )
    treated = _distribution((ADDED,), 0.75)
    partial = compare_assembly_distributions(reference, treated)
    known = compare_assembly_distributions(complete, treated)
    assert reference.unreported_fraction == 0
    assert reference.missing_assemblies == ("bound",)
    assert complete.missing_assemblies == ()
    assert partial.shifts[1].direction == "missing_conditions"
    assert partial.shifts[0] == known.shifts[0]
    assert partial.total_variation is None
    assert known.total_variation.value == 0.75


@pytest.mark.parametrize(
    "history",
    [{ADDED, BACKGROUND}, frozenset((ADDED, BACKGROUND)), {ADDED: 1, BACKGROUND: 2}],
)
def test_exposure_history_rejects_ambiguous_order(history):
    with pytest.raises(TypeError, match="ordered"):
        _distribution(history, 0.25)


def test_repeated_exposures_keep_the_declared_order():
    history = (BACKGROUND, ADDED, BACKGROUND)
    assert _distribution(iter(history), 0.25).exposures == history


def test_response_difference_compares_two_effects_with_the_same_appended_exposure():
    reference = _distribution((), 0.25)
    treated = _distribution((ADDED,), 0.5)
    background = _distribution((BACKGROUND,), 0.625)
    combined = _distribution((BACKGROUND, ADDED), 0.625)
    result = compare_assembly_responses(
        reference,
        treated,
        background,
        combined,
        neutral_margin=0.125,
        response_margin=0.0625,
    )
    assert result.response_margin == 0.0625
    assert result.intervention == ADDED
    assert result.with_background.shifts[1].direction == "within_margin"
    assert result.without_background.shifts[1].direction == "increased"
    assert result.response_differences[1].direction == "decreased"
    assert result.response_differences[1].change == FunctionalChange(
        -0.25, "dimensionless", (-0.375, -0.125)
    )
    reversed_context = replace(CONTEXT, states=tuple(reversed(STATES)))
    reordered = compare_assembly_responses(
        reference,
        treated,
        replace(background, context=reversed_context),
        replace(combined, context=reversed_context),
        response_margin=0.0625,
    )
    assert reordered.response_differences == result.response_differences
    swapped = replace(combined, exposures=(ADDED, BACKGROUND))
    with pytest.raises(ValueError, match="append the same intervention"):
        compare_assembly_responses(reference, treated, background, swapped)


def test_point_only_composition_keeps_estimate_without_interval_claims():
    original = _distribution((), 0.25)
    point_only = replace(
        original,
        fractions=tuple(
            _fraction(row.assembly_id, row.estimate.value, None)
            for row in original.fractions
        ),
    )
    comparison = compare_assembly_distributions(
        point_only, _distribution((ADDED,), 0.75)
    )
    assert comparison.total_variation == ThermodynamicQuantity(0.5, "dimensionless")
    assert comparison.shifts[1].direction == "unresolved"


@pytest.mark.parametrize(
    "changes",
    [
        {"basis": "signal_fraction"},
        {"normalization": "all detected signal"},
        {"conditions": "different concentration"},
        {"states": (STATES[0], AssemblyState("bound", (("target", 2),)))},
    ],
)
def test_incompatible_distribution_contexts_are_rejected(changes):
    reference = _distribution((), 0.25)
    treated = replace(
        _distribution((ADDED,), 0.75), context=replace(CONTEXT, **changes)
    )
    with pytest.raises(ValueError, match="matching contexts"):
        compare_assembly_distributions(reference, treated)


def test_invalid_totals_and_units_stop_distribution_ingestion():
    reference = _distribution((), 0.25)
    with pytest.raises(ValueError, match="more than one"):
        replace(
            reference,
            fractions=(_fraction("free", 0.875, None), reference.fractions[1]),
        )
    with pytest.raises(ValueError, match="dimensionless fractions"):
        AssemblyFraction("free", ThermodynamicQuantity(50, "percent"))
    with pytest.raises(ValueError, match="positive counts"):
        AssemblyState("invalid", (("target", 0),))


def test_unassigned_fraction_stays_on_the_original_denominator():
    reference = _distribution((), 0.25)
    measured = replace(
        reference,
        fractions=(_fraction("free", 0.25, None), reference.fractions[1]),
    )
    report = compare_assembly_distributions(measured, _distribution((ADDED,), 0.75))
    assert measured.missing_assemblies == ()
    assert measured.unreported_fraction == 0.5
    assert report.total_variation is None
    assert report.shifts[0].change.value == 0


def test_pkm2_replay_keeps_signal_fractions_and_conditional_assembly_evidence():
    script = (
        Path(__file__).resolve().parents[1]
        / "examples/replay_pkm2_assembly_distributions.py"
    )
    report = run_path(str(script))["run"]()
    assert report["study"]["basis"] == "signal_fraction"
    assert report["pairs"]["fbp_from_apo"]["shifts"][2]["direction"] == "increased"
    assert report["pairs"]["phe_from_apo"]["shifts"][2]["direction"] == "decreased"
    assert (
        report["pairs"]["addition_order"]["shifts"][2]["direction"] == "within_margin"
    )
    result = report["responses"]["phe_after_fbp"]
    assert result["with_background"]["shifts"][2]["direction"] == "within_margin"
    assert result["response_differences"][2]["direction"] == "increased"
    assert result["response_differences"][2]["change"]["value"] == pytest.approx(
        0.277, abs=0.001
    )
    missing = report["missing_control"]
    assert missing["missing_assemblies"] == ("dimer",)
    assert missing["comparison"]["total_variation"] is None
