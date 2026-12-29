"""Analytical controls in devguide/three_site_linkage.md."""

from dataclasses import replace
from itertools import permutations
from math import log, prod
from pathlib import Path

import pytest

import allomt

SITES = ("A", "B", "C")
CTX = allomt.BindingCycleContext(
    "three independent labels",
    "one preparation",
    allomt.ThermodynamicQuantity(300, "K"),
    "1 mol/L",
)
INPUTS = {
    (): 1,
    ("A",): 2,
    ("B",): 3,
    ("C",): 4,
    ("A", "B"): 12,
    ("A", "C"): 4,
    ("B", "C"): 9,
}
OPTS = dict(context=CTX, sites=SITES, provenance="analytical table")
FACTOR = "doi:10.1007/s00285-020-01540-8"
CYCLE = "doi:10.1016/j.tibs.2008.05.009"


def assess(weights, **kwargs):
    return allomt.assess_three_site_linkage(weights=weights, **(OPTS | kwargs))


@pytest.fixture
def examples(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import compare_three_site_linkage as app

    return {name: (prediction, actual) for name, prediction, actual in app.controls()}


def test_blind_prediction_and_common_baseline(examples):
    assert len(examples) == 7
    for name, factor in (("pairwise", 1), ("enhanced", 4), ("reversed AB", 0.25)):
        predicted, actual = examples[name]
        assert dict(predicted.weights) == INPUTS
        assert actual.pairwise_weight == predicted.predicted_weight == 18
        assert actual.three_site_factor == factor
        assert [row.when_vacant for row in actual.pairs] == [2, 0.5, 0.75]
        for row in actual.pairs:
            assert row.when_occupied / row.when_vacant == factor
        assert actual.coupling_change.unit == "kJ/mol"
        assert actual.coupling_change.bounds is None
        assert actual.coupling_change.value == pytest.approx(
            -0.00831446261815324 * 300 * log(factor)
        )
    assert examples["reversed AB"][1].pairs[0].when_occupied == 0.5
    for name, effect in (("independent", 1), ("triple only", 4)):
        predicted, actual = examples[name]
        assert predicted.predicted_weight == 1
        assert all(
            p.when_vacant == 1 and p.when_occupied == effect for p in actual.pairs
        )
        assert actual.three_site_factor == effect


def test_totals_by_occupancy_cannot_identify_three_site_interaction(examples):
    def totals(row):
        return tuple(sum(v for k, v in row.weights if len(k) == n) for n in range(4))

    independent, other = (examples[k][1] for k in ("independent", "same totals"))
    assert totals(independent) == totals(other) == (1, 3, 3, 1)
    assert independent.three_site_factor == 1
    assert other.three_site_factor == pytest.approx(4 / 3)


def test_marginalizing_independent_conformations_changes_the_effective_coupling(
    examples,
):
    def linkage(low):
        return allomt.predict_ensemble_linkage(
            CTX,
            probe="A",
            modulator="B",
            states=[
                allomt.EnsembleBindingState(
                    "L", "low", low, 1, 1, "independent within L"
                ),
                allomt.EnsembleBindingState(
                    "H", "high", 1 - low, 3, 3, "independent within H"
                ),
            ],
        ).association_ratio

    prediction, row = examples["mixture"]
    assert prediction.predicted_weight == 15.625
    assert dict(row.weights)[SITES] == 14
    # C enriches H from 1/2 to 3/4 before either A or B binds.
    assert row.pairs[0].when_vacant == linkage(0.5) == 1.25
    assert row.pairs[0].when_occupied == linkage(0.25) == 1.12
    assert row.three_site_factor == pytest.approx(112 / 125)
    assert row.coupling_change.value > 0


def test_conditional_cycles_match_two_site_free_energy_convention():
    def cycle(c, kd_a, kd_b):
        ctx = replace(CTX, conditions=f"C {c}")
        observations = [
            allomt.ConditionalBinding(
                ctx,
                ligand,
                partner,
                "dissociation_constant",
                allomt.ThermodynamicQuantity(value, "mol/L"),
                "independent calculation",
            )
            for ligand, other, pair in (("A", "B", kd_a), ("B", "A", kd_b))
            for partner, value in zip((None, other), pair, strict=True)
        ]
        return allomt.assess_thermodynamic_coupling(
            ctx, probe="A", modulator="B", observations=observations
        )

    vacant = cycle("vacant", (0.5, 0.25), (1 / 3, 1 / 6))
    occupied = cycle("occupied", (1, 2), (4 / 9, 8 / 9))
    actual = assess(INPUTS | {SITES: 4.5})
    for path in ("probe_path", "modulator_path"):
        initial = getattr(vacant, path).coupling_free_energy
        final = getattr(occupied, path).coupling_free_energy
        assert initial.value < 0 < final.value
        assert actual.coupling_change.value == pytest.approx(
            final.value - initial.value
        )


@pytest.mark.parametrize("sites", list(permutations(SITES)))
def test_site_permutations_and_input_ownership(sites):
    data = {k[::-1]: v for k, v in reversed(list(INPUTS.items()))}
    args = OPTS | dict(sites=sites)
    prediction = allomt.predict_pairwise_triple_weight(weights=data, **args)
    data[SITES] = 72
    result = assess(data, sites=sites)
    data.clear()
    assert prediction.predicted_weight == result.pairwise_weight == 18
    assert dict(result.weights)[sites] == 72 and len(prediction.weights) == 7
    assert result.context == CTX and result.provenance == OPTS["provenance"]
    assert [p.third_site for p in result.pairs] == list(reversed(sites))
    assert {p.third_site: p.when_vacant for p in result.pairs} == {
        "C": 2,
        "B": 0.5,
        "A": 0.75,
    }
    assert all(set(p.pair) == set(sites) - {p.third_site} for p in result.pairs)
    assert all(p.when_occupied == 4 * p.when_vacant for p in result.pairs)


@pytest.mark.parametrize("scale", [1e-250, 1e250, 1 / 104])
def test_scaling_and_separate_activity_factors(scale):
    activity = {"A": 0.5, "B": 4, "C": 3}
    scaled = {k: scale * v * prod(activity[s] for s in k) for k, v in INPUTS.items()}
    prediction = allomt.predict_pairwise_triple_weight(weights=scaled, **OPTS)
    assert prediction.predicted_weight / scale == pytest.approx(18 * 6)
    row = assess(scaled | {SITES: scale * 72 * 6})
    assert row.three_site_factor == pytest.approx(4)
    assert [p.when_occupied for p in row.pairs] == pytest.approx([8, 2, 3])


def test_nondefault_unit_policy_cannot_relabel_the_energy():
    puw = pytest.importorskip("pyunitwizard")
    with puw.context(default_form="pint", standard_units=["kcal/mol"]):
        result = assess(INPUTS | {SITES: 72})
        energy = result.coupling_change
        assert energy.unit == "kJ/mol"
        converted = puw.get_value(
            puw.quantity(energy.value, energy.unit), to_unit="kcal/mol"
        )
        assert converted == pytest.approx(-3.457887792986388 / 4.184)
        cold = replace(CTX, temperature=allomt.ThermodynamicQuantity(150, "K"))
        assert (
            assess(INPUTS | {SITES: 72}, context=cold).coupling_change.value
            == energy.value / 2
        )
        with pytest.raises(ValueError, match="K"):
            replace(CTX, temperature=allomt.ThermodynamicQuantity(300, "degC"))


def test_no_leakage_or_imputation():
    full = INPUTS | {SITES[::-1]: 18}
    with pytest.raises(ValueError, match="withhold"):
        allomt.predict_pairwise_triple_weight(weights=full, **OPTS)
    for key in full:
        with pytest.raises(ValueError, match="all 8"):
            assess({k: v for k, v in full.items() if k != key})
    with pytest.raises(ValueError, match="all 7"):
        allomt.predict_pairwise_triple_weight(weights={(): 1}, **OPTS)


@pytest.mark.parametrize("value", [0, -1, True, float("inf"), float("nan"), "1", None])
def test_invalid_weights(value):
    with pytest.raises(ValueError):
        assess(INPUTS | {SITES: value})


@pytest.mark.parametrize(
    "kw",
    [
        {"sites": ("A", "B", "B")},
        {"sites": ("A", "B")},
        {"sites": ("A", "B", "")},
        {"sites": "ABC"},
        {"sites": set(SITES)},
        {"context": "buffer"},
        {"provenance": ""},
    ],
)
def test_invalid_declarations(kw):
    with pytest.raises((ValueError, TypeError)):
        assess(INPUTS | {SITES: 18}, **kw)


@pytest.mark.parametrize("key", [("B", "A"), ("A", "A"), ("other",), "AB"])
def test_invalid_patterns(key):
    with pytest.raises((ValueError, TypeError)):
        assess(INPUTS | {key: 1})


def test_unrepresentable_quantities_are_rejected():
    for number, error in ((1e-250, "underflows"), (1e250, "exceeds")):
        weights = INPUTS | {("A", "B"): number, ("A", "C"): number}
        with pytest.raises(ValueError, match=error):
            allomt.predict_pairwise_triple_weight(weights=weights, **OPTS)
    with pytest.raises(ValueError, match="three-site factor"):
        assess(INPUTS | {("A", "B"): 1e-250, SITES: 1e250})


def test_offline_credit_and_caller_session_are_specific_to_the_calculation():
    forecast = allomt.predict_pairwise_triple_weight(weights=INPUTS, **OPTS)
    result = assess(INPUTS | {SITES: 4.5})
    assert forecast.attribution["status"] == result.attribution["status"] == "offline"
    assert [r["id"] for r in forecast.attribution["references"]] == [FACTOR]
    assert [r["id"] for r in result.attribution["references"]] == [FACTOR, CYCLE]
    result.attribution["references"][0]["authors"].clear()
    assert forecast.attribution["references"][0]["authors"]


def test_ackredit_reuse_and_route_isolation(monkeypatch):
    ackredit = pytest.importorskip("ackredit")
    nx = pytest.importorskip("networkx")
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import check_communication_routes

    with ackredit.session("application"), allomt.attribution():
        with pytest.raises(ValueError):
            assess(INPUTS)
        assert not ackredit.get_attribution().to_dict()["items"]
        with ackredit.capture("weights") as scope:
            forecast = allomt.predict_pairwise_triple_weight(weights=INPUTS, **OPTS)
            results = [assess(INPUTS | {SITES: value}) for value in (18, 4.5)]
        search, _ = check_communication_routes.run()
        session = ackredit.get_attribution()
    assert {item["id"] for item in scope.attribution.to_dict()["items"]} == {
        FACTOR,
        CYCLE,
    }
    assert scope.attribution.report("bibtex").count("@") == 2
    for result, refs in (
        (forecast, {FACTOR}),
        *((r, {FACTOR, CYCLE}) for r in results),
    ):
        record = result.attribution
        assert record["status"] == "recorded"
        captured = record["ackredit"]
        assert {item["id"] for item in captured["items"]} == refs
        assert all(u["roles"] == ["scientific_criterion"] for u in captured["uses"])
        assert captured["context"]["ackredit_version"] == ackredit.__version__
        assert ackredit.Attribution.from_dict(captured).report("bibtex").count(
            "@"
        ) == len(refs)
    route_refs = {
        "doi:10.1073/pnas.0810961106",
        "doi:10.1021/ct4008603",
        f"software:networkx:{nx.__version__}",
    }
    assert {
        item["id"] for item in search.attribution["ackredit"]["items"]
    } == route_refs
    assert {item["id"] for item in session.to_dict()["items"]} == route_refs | {
        FACTOR,
        CYCLE,
    }
