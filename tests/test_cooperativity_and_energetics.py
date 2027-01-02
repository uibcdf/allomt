"""Exercises for equivalent-site coupling, occupancy and reported ITC closure."""

from dataclasses import replace
from pathlib import Path

import pytest

import allomt as allo


@pytest.fixture
def context():
    return allo.BindingCycleContext(
        "two sites",
        "matched aqueous buffer",
        allo.ThermodynamicQuantity(298.15, "K"),
        "1 mol/L",
    )


def kd(value, bounds=None):
    return allo.ThermodynamicQuantity(value, "mol/L", bounds)


def test_stepwise_cooperativity_and_independent_site_witness(context):
    binding = allo.StepwiseDimerBinding(
        context, "L", kd(4e-8), kd(4e-6), "complete fit"
    )
    result = allo.assess_dimer_cooperativity(binding)
    assert result.stepwise_kd_ratio == 100
    assert result.association_factor == pytest.approx(0.04)
    assert result.direction == "weakened"
    strong, weak = result.independent_site_kd_mol_l
    assert strong + weak == pytest.approx(4e-6)
    assert strong * weak / (strong + weak) == pytest.approx(4e-8, rel=1e-12, abs=0)
    positive = allo.assess_dimer_cooperativity(replace(binding, first_kd=kd(2e-6)))
    assert positive.direction == "enhanced"
    assert positive.independent_site_kd_mol_l is None
    neutral = allo.assess_dimer_cooperativity(replace(binding, first_kd=kd(1e-6)))
    assert neutral.direction == "neutral"
    assert neutral.independent_site_kd_mol_l == pytest.approx((2e-6, 2e-6))
    unresolved = allo.assess_dimer_cooperativity(
        replace(binding, first_kd=kd(1e-6, (0.9e-6, 1.2e-6)))
    )
    assert unresolved.direction == "unresolved"
    assert unresolved.association_factor_bounds == pytest.approx((0.9, 1.2))


def test_free_and_total_population_roundtrip_and_detection_floor(context):
    binding = allo.StepwiseDimerBinding(
        context, "L", kd(4e-8), kd(4e-6), "complete fit"
    )
    direct = allo.predict_dimer_occupancy(binding, free_ligand_mol_l=4e-7)
    assert direct.fractions == pytest.approx((1 / 12, 5 / 6, 1 / 12))
    total = allo.predict_dimer_occupancy(
        binding, total_ligand_mol_l=4e-4, total_dimer_mol_l=4e-4
    )
    assert total.free_ligand_mol_l + 4e-4 * (
        total.fractions[1] + 2 * total.fractions[2]
    ) == pytest.approx(4e-4, rel=1e-12, abs=0)
    inferred = allo.assess_dimer_population_coupling(
        context, ligand="L", fractions=total.fractions, provenance="known control"
    )
    assert inferred.association_factor == pytest.approx(0.04)
    censored = allo.assess_dimer_population_coupling(
        context,
        ligand="L",
        fractions=direct.fractions,
        provenance="limit of quantitation",
        minimum_resolved_fraction=0.1,
    )
    assert censored.association_factor is None
    assert censored.status == "insufficient_population_support"
    assert censored.attribution["references"] == []
    missing = allo.assess_dimer_population_coupling(
        context,
        ligand="L",
        fractions=(None, 0.9, 0.08),
        provenance="one state unavailable",
    )
    assert missing.association_factor is None
    with pytest.raises(ValueError, match="must sum to one"):
        allo.assess_dimer_population_coupling(
            context, ligand="L", fractions=(0.2, 0.2, 0.2), provenance="misnormalized"
        )


def test_matched_energetic_closure_and_corrected_pdz3_signs(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    from replay_cooperativity_and_energetics import pdz3_case

    report = pdz3_case()
    long = report["alpha3_truncation_cript_9mer"]
    phosphorylated = report["tyr397_phosphorylation_cript_7mer"]
    short = report["alpha3_truncation_kketav"]
    assert long["component_estimates_kcal_mol"] == pytest.approx(
        (1.81547427, -0.57, 2.34)
    )
    assert phosphorylated["component_estimates_kcal_mol"] == pytest.approx(
        (0.80466772, -0.23, 1.02)
    )
    assert short["component_estimates_kcal_mol"] == pytest.approx(
        (0.51870205, 1.0, -0.4)
    )
    for row in report.values():
        assert row["contrast"]["point_closure_within_tolerance"] == (True, True)
    assert phosphorylated["reversed_entropy_sign_control"][
        "point_closure_within_tolerance"
    ] == (False, False)
    assert short["contrast"]["component_directions"] == ("unresolved",) * 3


def test_quantities_cannot_compare_different_peptides(context):
    h = allo.ThermodynamicQuantity(-6, "kJ/mol")
    penalty = allo.ThermodynamicQuantity(3, "kJ/mol")
    ref = allo.BindingEnergeticsObservation(
        context, "nine residues", "WT", kd(0.1), h, penalty, "source"
    )
    other = replace(ref, ligand="seven residues", condition="modified")
    with pytest.raises(ValueError, match="matched binding context and ligand"):
        allo.compare_binding_energetics(ref, other, closure_tolerance_kj_mol=0.1)


def test_scientific_credit_follows_the_executed_case(monkeypatch, context):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    from replay_cooperativity_and_energetics import cap_case, pdz3_case

    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("dimer case"), allo.attribution():
        cap_case()
        allo.assess_dimer_population_coupling(
            context, ligand="L", fractions=(0, 0.9, 0.1), provenance="not resolved"
        )
        bibliography = ackredit.get_attribution().report("bibtex")
    assert "10.1038/nsmb1132" in bibliography
    assert "85018-9" in bibliography
    assert "10.1074/jbc.M111.272583" not in bibliography
    with ackredit.session("energetics case"), allo.attribution():
        pdz3_case()
        bibliography = ackredit.get_attribution().report("bibtex")
    for doi in (
        "10.1073/pnas.0904492106",
        "10.1074/jbc.M111.272583",
        "10.1007/s12551-015-0169-3",
        "10.1371/journal.pone.0090030",
    ):
        assert doi.lower() in bibliography.lower()
    assert "10.1038/nsmb1132" not in bibliography
    assert "85018-9" not in bibliography
