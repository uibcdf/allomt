from dataclasses import replace

import pytest

from allomt import (
    BindingCycleContext,
    ConditionalBinding,
    FunctionalAssay,
    FunctionalExperiment,
    FunctionalReadout,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    assess_functional_modulation,
    assess_paired_functional_modulation,
    assess_thermodynamic_coupling,
    compare_state_populations,
)


@pytest.fixture
def context():
    return StatePopulationContext(
        "human receptor construct",
        "active loop",
        "fraction assigned to the active loop by the declared state reporter",
        "matched buffer and declared probe and modulator exposures",
        probe="A",
        temperature=ThermodynamicQuantity(300, "K"),
    )


def _estimate(context, modulator, value, bounds=None, unit="dimensionless"):
    return StatePopulation(
        context, modulator, ThermodynamicQuantity(value, unit, bounds), "population fit"
    )


def _compare(context, *observations, margin=0):
    return compare_state_populations(
        context, modulator="B", observations=observations, neutral_margin=margin
    )


def test_population_direction_and_bounds_follow_treated_minus_reference(context):
    reference = _estimate(context, None, 0.46, (0.44, 0.48))
    treated = _estimate(context, "B", 0.56, (0.52, 0.60))

    shift = _compare(context, treated, reference)

    assert shift.reference is reference
    assert shift.treated is treated
    assert shift.change.unit == "dimensionless"
    assert shift.change.value == pytest.approx(0.10)
    assert shift.change.bounds == pytest.approx((0.04, 0.16))
    assert shift.direction == "increased"


@pytest.mark.parametrize(
    ("value", "bounds", "direction"),
    [
        (0, (0, 0), "decreased"),
        (1, (1, 1), "increased"),
        (0.625, (0.625, 0.625), "within_margin"),
        (0.75, (0.625, 0.875), "unresolved"),
        (0.75, None, "unresolved"),
    ],
)
def test_population_direction_requires_the_full_interval(
    context, value, bounds, direction
):
    reference = _estimate(context, None, 0.5, (0.5, 0.5))
    treated = _estimate(context, "B", value, bounds)

    shift = _compare(context, reference, treated, margin=0.125)

    assert shift.change.value == value - 0.5
    assert shift.direction == direction
    if bounds is None:
        assert shift.change.bounds is None


def test_missing_population_preserves_available_observations(context):
    treated = _estimate(context, "B", 0.375)

    shift = _compare(context, treated)

    assert shift.reference is None
    assert shift.treated is treated
    assert shift.change is None
    assert shift.direction == "missing_conditions"


@pytest.mark.parametrize(
    ("value", "bounds", "unit"),
    [
        (50, (45, 55), "percent"),
        (0.5, (-0.1, 0.8), "dimensionless"),
        (0.5, (0.2, 1.1), "dimensionless"),
        (1.1, None, "dimensionless"),
    ],
)
def test_populations_use_enclosed_fractions(context, value, bounds, unit):
    with pytest.raises(ValueError, match="dimensionless fraction|lie in"):
        _estimate(context, None, value, bounds, unit)


@pytest.mark.parametrize(
    "field", ("target", "state", "state_definition", "conditions", "probe")
)
def test_population_estimates_require_matched_context(context, field):
    incompatible = replace(context, **{field: "different"})
    with pytest.raises(ValueError, match="share the declared context"):
        _compare(context, _estimate(incompatible, None, 0.5))


def test_population_conditions_have_one_sample_for_each_declared_intervention(context):
    reference = _estimate(context, None, 0.5)
    with pytest.raises(ValueError, match="one estimate"):
        _compare(context, reference, reference)
    with pytest.raises(ValueError, match="named modulator"):
        _compare(context, _estimate(context, "another ligand", 0.5))


def _affinity(context, modulator="B", complete=True):
    binding = BindingCycleContext(
        context.target, context.conditions, context.temperature, "1 mol/L standard"
    )
    observations = [
        ConditionalBinding(
            binding,
            "A",
            None,
            "standard_binding_free_energy",
            ThermodynamicQuantity(-5, "kJ/mol", (-5, -5)),
            "unoccupied affinity",
        )
    ]
    if complete:
        observations.append(
            ConditionalBinding(
                binding,
                "A",
                modulator,
                "standard_binding_free_energy",
                ThermodynamicQuantity(-7, "kJ/mol", (-7, -7)),
                "occupied affinity",
            )
        )
    return assess_thermodynamic_coupling(
        binding, probe="A", modulator=modulator, observations=observations
    )


def _assay(context):
    return FunctionalAssay(
        context.target,
        "pathway signal",
        "A",
        "B",
        context.conditions,
        "response units",
        site_id="distal site",
    )


def _readout(value):
    return FunctionalReadout(value, "response units", f"assay observation {value}")


def _functional(assay, complete=True):
    return assess_functional_modulation(
        assay,
        basal=_readout(1),
        probe_only=_readout(3),
        intervention_only=_readout(2),
        combined=_readout(6) if complete else None,
        neutral_margin=0,
    )


def test_design_report_keeps_matched_evidence_in_the_original_context_and_units(
    context,
):
    shift = _compare(
        context, _estimate(context, None, 0.5), _estimate(context, "B", 0.75)
    )
    affinity = _affinity(context)
    functional = _functional(_assay(context))

    result = assemble_conformational_design_evidence(
        shift, affinity=affinity, functional=functional
    )

    assert result.population is shift
    assert result.affinity is affinity
    assert result.functional is functional
    assert (
        result.affinity_match.status == result.functional_match.status == "compatible"
    )
    assert result.population.change.unit == "dimensionless"
    assert result.affinity.probe_path.coupling_free_energy.unit == "kJ/mol"
    assert result.functional.modulation.unit == "response units"
    assert result.functional.assay.site_id == "distal site"
    assert result.functional.direction == "unresolved"


def test_design_report_retains_incompatible_evidence_and_names_each_mismatch(context):
    shift = _compare(context)
    affinity = _affinity(
        replace(
            context,
            target="other construct",
            temperature=ThermodynamicQuantity(295, "K"),
        ),
        modulator="C",
    )
    functional = _functional(
        replace(_assay(context), probe="C", conditions="different buffer")
    )

    result = assemble_conformational_design_evidence(
        shift, affinity=affinity, functional=functional
    )

    assert result.affinity is affinity
    assert result.affinity_match.status == "incompatible"
    assert result.affinity_match.mismatches == ("target", "modulator", "temperature")
    assert result.functional is functional
    assert result.functional_match.status == "incompatible"
    assert result.functional_match.mismatches == ("conditions", "probe")


def test_design_report_distinguishes_missing_evidence_from_incomplete_contrasts(
    context,
):
    shift = _compare(context)
    missing = assemble_conformational_design_evidence(shift)
    incomplete = assemble_conformational_design_evidence(
        shift,
        affinity=_affinity(context, complete=False),
        functional=_functional(_assay(context), complete=False),
    )

    assert missing.affinity_match.status == missing.functional_match.status == "missing"
    assert incomplete.affinity_match.status == "incomplete"
    assert incomplete.affinity_match.missing == ("probe_binding_contrast",)
    assert incomplete.functional_match.status == "incomplete"
    assert incomplete.functional_match.missing == ("functional_modulation",)
    assert incomplete.affinity.probe_path.partner_free is not None
    assert incomplete.functional.basal is not None


def test_an_unspecified_temperature_leaves_the_affinity_match_incomplete(context):
    shift = _compare(replace(context, temperature=None))
    result = assemble_conformational_design_evidence(shift, affinity=_affinity(context))

    assert result.affinity_match.status == "incomplete"
    assert result.affinity_match.mismatches == ()
    assert result.affinity_match.missing == ("temperature",)


def test_design_report_accepts_an_existing_paired_function_result(context):
    paired = assess_paired_functional_modulation(
        _assay(context),
        experiments=(
            FunctionalExperiment(
                "paired assay", *[(_readout(value),) for value in (1, 3, 2, 6)]
            ),
        ),
        neutral_margin=0,
    )

    result = assemble_conformational_design_evidence(
        _compare(context), functional=paired
    )

    assert result.functional is paired
    assert result.functional_match.status == "compatible"
    assert result.functional.modulation.value == 2
