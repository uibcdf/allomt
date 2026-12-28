from dataclasses import replace
from math import log

import pytest

from allomt import (
    BindingCycleContext,
    ConditionalBinding,
    EnsembleBindingState,
    ThermodynamicQuantity,
    assess_thermodynamic_coupling,
    predict_ensemble_linkage,
)

CONTEXT = BindingCycleContext(
    "two-site model", "equilibrium", ThermodynamicQuantity(300, "K"), "1 mol/L"
)
A = EnsembleBindingState("A", "x < 0", 0.75, 1, 1, "synthetic A")
B = EnsembleBindingState("B", "x >= 0", 0.25, 9, 3, "synthetic B")


def _predict(states, probe="R", modulator="M"):
    return predict_ensemble_linkage(
        CONTEXT, probe=probe, modulator=modulator, states=states
    )


@pytest.mark.parametrize(
    "preferences, expected",
    [((1, 3), 5 / 3), ((3, 1), 3 / 5), ((1, 1), 1)],
)
def test_same_redistribution_compatible_with_three_linkage_outcomes(
    preferences, expected
):
    a, b = preferences
    model = _predict([replace(A, probe_factor=a), replace(B, probe_factor=b)])
    assert [s.modulator_only for s in model.states] == [0.25, 0.75]
    assert model.association_ratio == expected


def test_conditional_distributions_and_reciprocity():
    model = _predict(iter([A, B]))
    assert model.context == CONTEXT
    assert (model.probe, model.modulator) == ("R", "M")
    assert [s.reference for s in model.states] == [A, B]
    assert [s.probe_only for s in model.states] == [0.5, 0.5]
    assert [s.both for s in model.states] == [0.1, 0.9]
    reverse = _predict(
        [
            replace(s, modulator_factor=s.probe_factor, probe_factor=s.modulator_factor)
            for s in (B, A)
        ],
        probe="M",
        modulator="R",
    )
    assert reverse.association_ratio == model.association_ratio
    for s, r in zip(model.states, reversed(reverse.states), strict=True):
        assert s.reference.state == r.reference.state
        assert (s.modulator_only, s.probe_only, s.both) == (
            r.probe_only,
            r.modulator_only,
            r.both,
        )


def test_consistent_sign_with_a_separately_specified_conditional_binding_cycle():
    # Both directions have Kd_occupied/Kd_vacant = 3/5.
    cycle = assess_thermodynamic_coupling(
        CONTEXT,
        probe="R",
        modulator="M",
        observations=[
            ConditionalBinding(
                CONTEXT,
                ligand,
                partner,
                "dissociation_constant",
                ThermodynamicQuantity(kd, "mol/L"),
                "analytical cycle",
            )
            for ligand, partner, kd in [
                ("R", None, 5e-6),
                ("R", "M", 3e-6),
                ("M", None, 10e-6),
                ("M", "R", 6e-6),
            ]
        ],
    )
    ratio = _predict([A, B]).association_ratio
    for path in (cycle.probe_path, cycle.modulator_path):
        energy = path.coupling_free_energy
        assert energy.unit == "kJ/mol"
        assert energy.value == pytest.approx(-0.00831446261815324 * 300 * log(ratio))


def test_splitting_an_indistinguishable_state_preserves_the_forecast():
    split = _predict(
        [
            replace(A, state="A1", definition="x < -1", population=0.25),
            replace(A, state="A2", definition="-1 <= x < 0", population=0.50),
            B,
        ]
    )
    original = _predict([A, B])
    assert split.association_ratio == original.association_ratio
    assert split.states[-1] == original.states[-1]
    for condition in ("probe_only", "modulator_only", "both"):
        assert sum(getattr(s, condition) for s in split.states) == pytest.approx(1)


@pytest.mark.parametrize("scale", [1e-250, 1e250])
def test_invariance_even_when_unscaled_products_would_overflow_or_underflow(scale):
    result = _predict(
        [
            replace(
                s,
                probe_factor=s.probe_factor * scale,
                modulator_factor=s.modulator_factor * 2 * scale,
            )
            for s in (A, B)
        ]
    )
    assert result.association_ratio == pytest.approx(5 / 3)
    assert result.states[1].both == pytest.approx(0.9)


def test_independent_preferences_can_both_redistribute_without_linkage():
    # The two sites favor different, independent coordinates of a square.
    model = _predict(
        EnsembleBindingState(f"{x}{y}", f"x={x} y={y}", 0.25, m, r, "factorized")
        for x, m in enumerate([1, 9])
        for y, r in enumerate([1, 3])
    )
    assert model.association_ratio == 1
    assert [s.modulator_only for s in model.states] == [0.05, 0.05, 0.45, 0.45]
    assert [s.probe_only for s in model.states] == [0.125, 0.375, 0.125, 0.375]


def test_single_state_and_roundoff_in_probability_mass():
    one = _predict([replace(B, population=1)])
    assert one.association_ratio == one.states[0].both == 1
    almost = _predict(
        [replace(A, population=0.75 - 1e-14), replace(B, modulator_factor=1)]
    )
    assert almost.association_ratio == 1
    assert sum(s.modulator_only for s in almost.states) == pytest.approx(1)


@pytest.mark.parametrize(
    "field, value",
    [
        ("population", 0),
        ("population", 1.1),
        ("population", float("nan")),
        ("modulator_factor", -1),
        ("modulator_factor", float("inf")),
        ("probe_factor", True),
        ("probe_factor", 0),
        ("state", " "),
        ("definition", ""),
        ("provenance", None),
    ],
)
def test_reject_invalid_state(field, value):
    with pytest.raises(ValueError, match=field):
        replace(A, **{field: value})


def test_reject_incomplete_misidentified_and_out_of_range_inputs():
    with pytest.raises(TypeError, match="BindingCycleContext"):
        predict_ensemble_linkage(None, modulator="M", probe="R", states=[A, B])
    with pytest.raises(TypeError, match="EnsembleBindingState"):
        _predict([A, None])
    with pytest.raises(ValueError, match="distinct"):
        _predict([A, B], probe="M")
    with pytest.raises(ValueError, match="one populated"):
        _predict([])
    with pytest.raises(ValueError, match="unique"):
        _predict([A, replace(B, state="A")])
    for states in ([A], [A, B, replace(B, state="C")]):
        with pytest.raises(ValueError, match="sum to one"):
            _predict(states)
    with pytest.raises(ValueError, match="underflows"):
        _predict([replace(A, probe_factor=1e-300), replace(B, probe_factor=1e300)])
    with pytest.raises(ValueError, match="exceeds"):
        _predict(
            [
                replace(A, population=1, modulator_factor=1e-15, probe_factor=1e-15),
                replace(
                    B, population=1e-310, modulator_factor=1e300, probe_factor=1e300
                ),
            ]
        )
