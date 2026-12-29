from dataclasses import replace
from decimal import localcontext
from math import log, log1p, nextafter

import pytest

from allomt import (
    BindingCycleContext,
    ConditionalBinding,
    ThermodynamicQuantity,
    assess_thermodynamic_coupling,
)


def _energy(value, bounds=None):
    return ThermodynamicQuantity(value, "kJ/mol", bounds)


@pytest.fixture
def binding_cycle():
    context = BindingCycleContext(
        "reference receptor",
        "same equilibrium buffer and construct",
        ThermodynamicQuantity(300, "K"),
        "1 mol/L concentration standard",
    )

    def observation(ligand, occupant, value, bounds=None, *, endpoint="energy"):
        if endpoint == "kd":
            quantity = ThermodynamicQuantity(value, "mol/L", bounds)
            name = "dissociation_constant"
        else:
            quantity = _energy(value, bounds)
            name = "standard_binding_free_energy"
        return ConditionalBinding(
            context,
            ligand,
            occupant,
            name,
            quantity,
            f"source for {ligand} with {occupant}",
        )

    def assess(*observations, **options):
        return assess_thermodynamic_coupling(
            context, probe="A", modulator="B", observations=observations, **options
        )

    return observation, assess


def test_conditional_affinity_ratio_uses_occupied_minus_free_and_encloses_bounds(
    binding_cycle,
):
    observation, assess = binding_cycle
    free = observation("A", None, 8e-9, (7e-9, 9e-9), endpoint="kd")
    bound = observation("A", "B", 2e-9, (1e-9, 3e-9), endpoint="kd")
    result = assess(bound, free)
    energy = result.probe_path.coupling_free_energy
    rt = 0.00831446261815324 * 300

    assert result.probe_path.partner_free is free
    assert result.probe_path.partner_bound is bound
    assert energy.unit == "kJ/mol"
    assert energy.value == pytest.approx(rt * log(2 / 8))
    assert energy.bounds == pytest.approx((rt * log(1 / 9), rt * log(3 / 7)))
    assert result.probe_path.affinity == "stronger_binding"
    assert result.modulator_path.affinity == "missing_path"
    assert result.cycle_residual is None
    assert result.closure == "missing_path"


@pytest.mark.parametrize(
    ("value", "bounds", "outcome"),
    [
        (-5.5, (-5.6, -5.4), "weaker_binding"),
        (-5.5, (-6.2, -5.4), "unresolved"),
        (-6, (-6.05, -5.95), "within_margin"),
        (-10, None, "unresolved"),
    ],
)
def test_affinity_decisions_use_the_entire_interval(
    binding_cycle, value, bounds, outcome
):
    observation, assess = binding_cycle
    result = assess(
        observation("A", None, -6, (-6, -6)),
        observation("A", "B", value, bounds),
        neutral_margin=_energy(0.1),
    )
    assert result.probe_path.affinity == outcome
    assert result.probe_path.coupling_free_energy.value == value + 6


@pytest.mark.parametrize(
    ("modulator_score", "modulator_bounds", "residual", "closure_bounds", "status"),
    [
        (-11, (-11.25, -10.75), 0, (-0.5, 0.5), "within_tolerance"),
        (-9.5, (-9.75, -9.25), -1.5, (-2, -1), "inconsistent"),
        (-10.5, (-10.75, -10.25), -0.5, (-1, 0), "unresolved"),
        (-11, None, 0, None, "unresolved"),
    ],
)
def test_cycle_closure_preserves_both_path_estimates(
    binding_cycle, modulator_score, modulator_bounds, residual, closure_bounds, status
):
    observation, assess = binding_cycle
    result = assess(
        observation("A", None, -8, (-8, -8)),
        observation("A", "B", -10, (-10.25, -9.75)),
        observation("B", None, -9, (-9, -9)),
        observation("B", "A", modulator_score, modulator_bounds),
        closure_tolerance=_energy(0.5),
    )
    assert result.probe_path.coupling_free_energy == _energy(-2, (-2.25, -1.75))
    assert result.modulator_path.coupling_free_energy.value == modulator_score + 9
    assert result.cycle_residual == _energy(residual, closure_bounds)
    assert result.closure == status


def test_reciprocal_paths_can_use_different_compatible_endpoints(binding_cycle):
    observation, assess = binding_cycle
    delta = 0.00831446261815324 * 300 * log(0.5)
    result = assess(
        observation("A", None, 2e-8, (2e-8, 2e-8), endpoint="kd"),
        observation("A", "B", 1e-8, (1e-8, 1e-8), endpoint="kd"),
        observation("B", None, 0, (0, 0)),
        observation("B", "A", delta, (delta, delta)),
        closure_tolerance=_energy(1e-12),
    )
    assert result.cycle_residual.value == pytest.approx(0, abs=1e-12)
    assert result.closure == "within_tolerance"


def test_partial_reciprocal_evidence_survives_an_absent_binding_direction(
    binding_cycle,
):
    observation, assess = binding_cycle
    reciprocal = (
        observation("B", None, -10, (-10, -10)),
        observation("B", "A", -11, (-11, -11)),
    )
    result = assess(*reciprocal, observation("A", None, -1))
    assert result.probe_path.partner_free.estimate.value == -1
    assert result.probe_path.partner_bound is None
    assert result.probe_path.affinity == "missing_path"
    assert result.modulator_path.affinity == "stronger_binding"
    assert result.closure == "missing_path"


def test_dissociation_constant_ratio_stays_finite_over_a_large_range(binding_cycle):
    observation, assess = binding_cycle
    result = assess(
        observation("A", None, 1e300, endpoint="kd"),
        observation("A", "B", 1e-300, endpoint="kd"),
    )
    assert result.probe_path.coupling_free_energy.value == pytest.approx(
        -600 * log(10) * 0.00831446261815324 * 300
    )


def test_dissociation_constant_ratio_preserves_the_sign_near_equality(binding_cycle):
    observation, assess = binding_cycle
    vacant = 1e-9
    occupied = nextafter(vacant, 0.0)
    result = assess(
        observation("A", None, vacant, (vacant, vacant), endpoint="kd"),
        observation("A", "B", occupied, (occupied, occupied), endpoint="kd"),
    )
    assert result.probe_path.coupling_free_energy.value < 0
    assert result.probe_path.affinity == "stronger_binding"


def _kd_cycle(binding_cycle, x, y, *, occupied=None, bounds=None, **options):
    observation, assess = binding_cycle

    def kd(ligand, partner, value, interval=None):
        return observation(
            ligand, partner, value, interval or (value, value), endpoint="kd"
        )

    return assess(
        kd("A", None, x),
        kd("A", "B", x / 4 if occupied is None else occupied, bounds),
        kd("B", None, y),
        kd("B", "A", y / 4),
        **options,
    )


@pytest.mark.parametrize(
    ("x", "y"), [(1e-6, 1e-8), (1e300, 1e290), (1e-300, 1e-290), (1e-300, 1e300)]
)
def test_equal_kd_ratios_close_exactly_at_every_scale(binding_cycle, x, y):
    for first, second in ((x, y), (y, x)):
        result = _kd_cycle(binding_cycle, first, second)
        assert result.probe_path.coupling_free_energy == (
            result.modulator_path.coupling_free_energy
        )
        assert result.cycle_residual == _energy(0, (0, 0))
        assert result.closure == "within_tolerance"


def test_kd_closure_preserves_one_step_changes_and_interval_endpoints(binding_cycle):
    x, y = 1e-6, 1e-8
    low, high = nextafter(x / 4, 0), nextafter(x / 4, x)
    rt = 0.00831446261815324 * 300
    for occupied in (low, high):
        result = _kd_cycle(binding_cycle, x, y, occupied=occupied)
        expected = rt * log1p((occupied - x / 4) / (x / 4))
        assert result.cycle_residual.value == pytest.approx(expected, abs=0, rel=1e-14)
        assert result.closure == "inconsistent"
        relaxed = _kd_cycle(
            binding_cycle, x, y, occupied=occupied, closure_tolerance=_energy(1e-12)
        )
        assert relaxed.closure == "within_tolerance"
    bounded = _kd_cycle(binding_cycle, x, y, bounds=(x / 4, high))
    assert bounded.cycle_residual.value == bounded.cycle_residual.bounds[0] == 0
    assert bounded.cycle_residual.bounds[1] > 0
    assert bounded.closure == "unresolved"


def test_kd_residual_resolves_a_difference_lost_in_rounded_path_energies(binding_cycle):
    observation, assess = binding_cycle
    n = 2**52
    # Ratio of ratios = (n+1)(n-1)/n**2. All four values are exact.
    rows = [
        observation("A", None, n, (n, n), endpoint="kd"),
        observation("A", "B", n + 1, (n + 1, n + 1), endpoint="kd"),
        observation("B", None, n - 1, (n - 1, n - 1), endpoint="kd"),
        observation("B", "A", n, (n, n), endpoint="kd"),
    ]
    with localcontext(prec=6):
        result = assess(*rows)
    expected = 0.00831446261815324 * 300 * log1p(-1 / n**2)
    assert result.cycle_residual.value == pytest.approx(expected, abs=0, rel=1e-14)
    assert result.closure == "inconsistent"
    rows[0] = replace(rows[0], estimate=replace(rows[0].estimate, bounds=None))
    unbounded = assess(*rows)
    assert unbounded.cycle_residual.value == result.cycle_residual.value
    assert unbounded.cycle_residual.bounds is None
    assert unbounded.closure == "unresolved"


def test_cycle_rejects_crossed_metadata_and_duplicate_conditions(binding_cycle):
    observation, assess = binding_cycle
    free = observation("A", None, -5)
    bound = observation("A", "B", -7)
    for other in (
        replace(free.context, target="another receptor"),
        replace(free.context, conditions="different pH"),
        replace(free.context, temperature=ThermodynamicQuantity(301, "K")),
        replace(free.context, standard_state="other reference"),
    ):
        with pytest.raises(ValueError, match="declared binding context"):
            assess(free, replace(bound, context=other))
    with pytest.raises(ValueError, match="identify a state of this cycle"):
        assess(free, replace(bound, occupied_by="C"))
    with pytest.raises(ValueError, match="at most one"):
        assess(free, free)
    with pytest.raises(ValueError, match="same endpoint"):
        assess(free, observation("A", "B", 5e-9, endpoint="kd"))


def test_explicit_units_and_endpoint_validation(binding_cycle):
    observation, assess = binding_cycle
    free = observation("A", None, 1e-9, endpoint="kd")
    with pytest.raises(ValueError, match="must be supplied in mol/L"):
        replace(free, estimate=ThermodynamicQuantity(1, "nM"))
    with pytest.raises(ValueError, match="must be positive"):
        replace(free, estimate=ThermodynamicQuantity(1e-9, "mol/L", (0, 2e-9)))
    with pytest.raises(ValueError, match="equilibrium dissociation constant"):
        replace(free, endpoint="docking_score")
    with pytest.raises(ValueError, match="fixed value in K"):
        replace(free.context, temperature=ThermodynamicQuantity(25, "C"))
    with pytest.raises(ValueError, match="fixed value in kJ/mol"):
        assess(free, neutral_margin=ThermodynamicQuantity(1, "kcal/mol"))
    with pytest.raises(ValueError, match="nonnegative"):
        assess(free, closure_tolerance=_energy(-1))
