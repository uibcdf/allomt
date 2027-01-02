"""Replay portable CAP and PDZ3 cases with explicit model and assay controls."""

import argparse
import json
from dataclasses import asdict, replace
from pathlib import Path

from replay_cap_camp_cooperativity import CAP, DEFAULT_INPUT, replay

import allomt as allo
from allomt._ackredit import record

DATA = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/cooperativity_energetics/pdz3_itc.json"
)
KCAL_TO_KJ = 4.184
PDZ3_SOURCES = {
    "10.1073/pnas.0904492106": (
        "Hidden dynamic allostery in a PDZ domain",
        [
            "Petit, Chad M.",
            "Zhang, Jun",
            "Sapienza, Paul J.",
            "Fuentes, Ernesto J.",
            "Lee, Andrew L.",
        ],
        2009,
    ),
    "10.1074/jbc.M111.272583": (
        "Phosphorylation of a PDZ domain extension modulates binding affinity and interdomain interactions in PSD-95",
        ["Zhang, Jun", "Petit, Chad M.", "King, David S.", "Lee, Andrew L."],
        2011,
    ),
    "10.1007/s12551-015-0169-3": (
        "Contrasting roles of dynamics in protein allostery: NMR and structural studies of CheY and the third PDZ domain from PSD-95",
        ["Lee, Andrew L."],
        2015,
    ),
    "10.1371/journal.pone.0090030": (
        "Post-translational modifications modulate ligand recognition by the third PDZ domain of the MAGUK protein PSD-95",
        [
            "Murciano-Calles, Javier",
            "Corbi-Verge, Carles",
            "Candel, Adela M.",
            "Luque, Irene",
            "Martinez, Jose C.",
        ],
        2014,
    ),
}


def _source(doi):
    title, authors, year = PDZ3_SOURCES[doi]
    return {
        "id": f"doi:{doi}",
        "doi": doi,
        "type": "article",
        "title": title,
        "authors": authors,
        "year": year,
    }


def cap_case():
    source = json.loads(DEFAULT_INPUT.read_text())
    steps = source["itc"]["steps"]
    context = allo.BindingCycleContext(
        source["construct"],
        source["itc"]["buffer"]
        + "; illustrative temperature from NMR for energy scale",
        allo.ThermodynamicQuantity(source["nmr"]["temperature_kelvin"], "K"),
        "1 mol/L",
    )
    binding = allo.StepwiseDimerBinding(
        context,
        source["ligand"],
        *(
            allo.ThermodynamicQuantity(step["kd_micromolar"] * 1e-6, "mol/L")
            for step in steps
        ),
        source["itc"]["source"],
    )
    comparisons = []
    for dimer in (0.2e-3, 0.4e-3):
        for equivalents in (1, 2):
            total = allo.predict_dimer_occupancy(
                binding, total_ligand_mol_l=dimer * equivalents, total_dimer_mol_l=dimer
            )
            free = allo.predict_dimer_occupancy(
                binding, free_ligand_mol_l=dimer * equivalents
            )
            restored = allo.assess_dimer_population_coupling(
                context,
                ligand=binding.ligand,
                fractions=total.fractions,
                provenance="calculated fractions for the round-trip control",
            )
            comparisons.append(
                {
                    "total_ligand_per_dimer": equivalents,
                    "mass_balance": asdict(total),
                    "if_total_were_used_as_free": asdict(free),
                    "population_ratio_round_trip": asdict(restored),
                }
            )
    return {
        "sequential_coupling": asdict(allo.assess_dimer_cooperativity(binding)),
        "declared_dimer_totals_molar": [0.2e-3, 0.4e-3],
        "interpretation": "illustrative totals applied to the ITC fit; no observed NMR fractions supplied",
        "total_vs_free": comparisons,
        "attribution": record("cap_dimer_total_examples", sources=(CAP,)),
        "legacy_tutorial_contrast": replay()["binding"]["second_minus_first"],
    }


def _quantity(value, error, scale, unit):
    bounds = (
        None if error is None else ((value - error) * scale, (value + error) * scale)
    )
    return allo.ThermodynamicQuantity(value * scale, unit, bounds)


def _condition(case, context, index, endpoint):
    values = case[f"{endpoint}_kd_h_entropy"]
    errors = case[f"{endpoint}_printed_errors"] or (None,) * 3
    kd, h, entropy = (
        _quantity(value, error, scale, unit)
        for value, error, scale, unit in zip(
            values,
            errors,
            (1e-6, KCAL_TO_KJ, KCAL_TO_KJ),
            ("mol/L", "kJ/mol", "kJ/mol"),
            strict=True,
        )
    )
    return allo.BindingEnergeticsObservation(
        context,
        case["ligand"],
        case["conditions"][index],
        kd,
        h,
        entropy,
        case["source"],
    )


def pdz3_case(path=DATA):
    data = json.loads(path.read_text())
    tolerance = data["closure_tolerance_kcal_mol"] * KCAL_TO_KJ
    result = {}
    for name, case in data["cases"].items():
        context = allo.BindingCycleContext(
            "PSD-95 PDZ3",
            case["buffer"],
            allo.ThermodynamicQuantity(data["temperature_kelvin"], "K"),
            "1 mol/L",
        )
        reference = _condition(case, context, 0, "reference")
        perturbed = _condition(case, context, 1, "perturbed")
        comparison = allo.compare_binding_energetics(
            reference, perturbed, closure_tolerance_kj_mol=tolerance
        )
        sources = [_source(case["data_doi"])]
        row = {
            "contrast": asdict(comparison),
            "kd_ratio": perturbed.kd.value / reference.kd.value,
            "component_estimates_kcal_mol": [
                x.value / KCAL_TO_KJ
                for x in (
                    comparison.free_energy_change,
                    comparison.enthalpy_change,
                    comparison.entropy_term_change,
                )
            ],
        }
        if "correction_doi" in case:
            sources.append(_source(case["correction_doi"]))
            # Deliberately reverse both corrected signs to test the reported error type.
            negative = [
                replace(
                    obs,
                    minus_t_entropy=allo.ThermodynamicQuantity(
                        -obs.minus_t_entropy.value, "kJ/mol"
                    ),
                )
                for obs in (reference, perturbed)
            ]
            failed = allo.compare_binding_energetics(
                *negative, closure_tolerance_kj_mol=tolerance
            )
            row["reversed_entropy_sign_control"] = asdict(failed)
        row["attribution"] = record("pdz3_energetics_observations", sources=sources)
        result[name] = row
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("cap", "pdz3", "all"), default="all")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path)
    args = parser.parse_args()

    def run():
        return {
            name: f()
            for name, f in (("cap", cap_case), ("pdz3", pdz3_case))
            if args.case in (name, "all")
        }

    if args.bibtex is None:
        result = run()
    else:
        import ackredit

        with (
            ackredit.session("Cooperativity and energetic contrasts"),
            allo.attribution(),
        ):
            result = run()
            args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
