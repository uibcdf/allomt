"""Replay published CAP–cAMP thermodynamics and the evidence from NMR."""

import argparse
import json
from math import isclose, isfinite, log, sqrt
from pathlib import Path

import allomt
from allomt._ackredit import record
from allomt.thermodynamic_coupling import _GAS_CONSTANT

DEFAULT_INPUT = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/cap_camp/observations.json"
)
CAP = {
    "id": "doi:10.1038/nsmb1132",
    "doi": "10.1038/nsmb1132",
    "type": "article",
    "title": "Dynamically driven protein allostery",
    "authors": [
        "Popovych, Nataliya",
        "Sun, Shangjin",
        "Ebright, Richard H.",
        "Kalodimos, Charalampos G.",
    ],
    "journal": "Nature Structural & Molecular Biology",
    "year": 2006,
    "volume": "13",
    "pages": "831--838",
}
ADAIR = {
    "id": "doi:10.1016/s0021-9258(18)85018-9",
    "doi": "10.1016/S0021-9258(18)85018-9",
    "type": "article",
    "title": "The hemoglobin system. VI. The oxygen dissociation curve of hemoglobin",
    "authors": ["Adair, Gilbert S."],
    "journal": "Journal of Biological Chemistry",
    "year": 1925,
    "volume": "63",
    "pages": "529--545",
}
ENERGY_TERMS = ("delta_g_kcal_mol", "delta_h_kcal_mol", "minus_t_delta_s_kcal_mol")


def _fractions(first, second, ligand):
    weights = (1, ligand / first, (ligand / first) * (ligand / second))
    total = sum(weights)
    return tuple(weight / total for weight in weights)


def _compare_itc(itc):
    if itc["constant_convention"] != "macroscopic sequential dissociation":
        raise ValueError("require sequential macroscopic dissociation constants")
    before, after = itc["steps"]
    first, second = (step["kd_micromolar"] for step in (before, after))
    if any(not isfinite(kd) or kd <= 0 for kd in (first, second)):
        raise ValueError(
            "both stepwise dissociation constants must be finite and positive"
        )
    for row in (before, after):
        free_energy, enthalpy, entropy_term = (row[key] for key in ENERGY_TERMS)
        if not all(isfinite(value) for value in (free_energy, enthalpy, entropy_term)):
            raise ValueError("printed ITC energy terms must be finite")
        if not isclose(free_energy, enthalpy + entropy_term, abs_tol=0.15):
            raise ValueError(
                "printed ITC energy terms do not close at one decimal place"
            )

    # An independent symmetric dimer has statistical weights 1, 2x, x^2.
    # Match its free-ligand midpoint to the fitted dimer before comparing curves.
    midpoint = sqrt(first * second)
    independent_steps = (midpoint / 2, 2 * midpoint)
    unequal_sites = None
    if second > 4 * first:
        weak = (second + sqrt(second * (second - 4 * first))) / 2
        strong = first * second / weak
        unequal_sites = {
            "stronger_site_kd_micromolar": strong,
            "weaker_site_kd_micromolar": weak,
            "reconstructed_stepwise_kd_micromolar": (
                (strong * weak) / (strong + weak),
                strong + weak,
            ),
        }
    points = sorted({0, first, midpoint, second})
    return {
        "reported_steps": [before, after],
        "second_minus_first": {
            key: round(after[key] - before[key], 1) for key in ENERGY_TERMS
        },
        "stepwise_kd_ratio": second / first,
        "independent_kd_ratio": independent_steps[1] / independent_steps[0],
        "equivalent_site_model": {
            "intrinsic_kd_if_other_site_empty_micromolar": 2 * first,
            "intrinsic_kd_if_other_site_bound_micromolar": second / 2,
            "intrinsic_kd_ratio": second / (4 * first),
            "microscopic_association_factor": 4 * first / second,
        },
        "matched_midpoint_null_stepwise_kd_micromolar": independent_steps,
        "occupancy_equivalent_unequal_independent_sites": unequal_sites,
        "free_ligand_at_maximum_one_bound_micromolar": midpoint,
        "maximum_one_bound_fraction": _fractions(first, second, midpoint)[1],
        "occupancy_order": [0, 1, 2],
        "illustrative_free_ligand_points": [
            {
                "free_camp_micromolar": ligand,
                "reported_step_model_fractions": _fractions(first, second, ligand),
                "matched_independent_model_fractions": _fractions(
                    *independent_steps, ligand
                ),
            }
            for ligand in points
        ],
        "attribution": record(
            "cap_camp_sequential_occupancy",
            (
                ADAIR,
                "binding polynomial over populations with zero, one or two ligands",
            ),
            sources=(CAP,),
        ),
    }


def _compare_nmr(nmr, thermodynamics):
    estimate1, estimate2 = nmr["order_parameter_entropy_estimates_kcal_mol"]
    # In fast exchange the paper's fit identifies k_ex and p_A p_B (delta omega)^2.
    # Vary p_B around the paper's illustrative 0.10, while keeping that product fixed.
    reference_population = 0.10
    exchange = nmr["representative_cpmg_fit"]
    return {
        "reported_evidence": nmr,
        "second_minus_first_order_parameter_entropy_estimate_kcal_mol": round(
            estimate2 - estimate1, 1
        ),
        "second_minus_first_total_itc_entropy_term_kcal_mol": thermodynamics[
            "second_minus_first"
        ]["minus_t_delta_s_kcal_mol"],
        "thermodynamic_scale_check": {
            "temperature_kelvin_from_nmr_not_an_itc_temperature_measurement": nmr[
                "temperature_kelvin"
            ],
            "rt_ln_stepwise_kd_ratio_kcal_mol": (
                _GAS_CONSTANT
                * nmr["temperature_kelvin"]
                / 4.184
                * log(thermodynamics["stepwise_kd_ratio"])
            ),
        },
        "fast_exchange_identifiability_control": {
            "nature": "hypothetical populations at one representative fitted rate",
            "fixed_total_exchange_rate_per_s": exchange["k_exchange_per_s"],
            "reference_excited_population": reference_population,
            "alternatives": [
                {
                    "excited_population": population,
                    "relative_chemical_shift_separation": sqrt(
                        reference_population
                        * (1 - reference_population)
                        / (population * (1 - population))
                    ),
                }
                for population in (0.05, reference_population, 0.20)
            ],
        },
        "attribution": record(
            "cap_camp_nmr_evidence",
            (
                CAP,
                "state-matched comparison of reported NMR observables and fast-exchange identifiability",
            ),
            sources=(CAP,),
        ),
    }


def replay(path=DEFAULT_INPUT, *, with_nmr=False):
    """Reproduce the published fit summaries and the chosen analytical controls."""
    source = json.loads(path.read_text(encoding="utf-8"))
    if source["source_doi"] != CAP["doi"]:
        raise ValueError("expected the curated CAP–cAMP source")
    itc = _compare_itc(source["itc"])
    result = {
        "source_doi": source["source_doi"],
        "construct": source["construct"],
        "ligand": source["ligand"],
        "binding": itc,
    }
    if with_nmr:
        result["nmr"] = _compare_nmr(source["nmr"], itc)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--with-nmr", action="store_true")
    parser.add_argument("--bibtex", type=Path)
    args = parser.parse_args()
    if args.bibtex is None:
        result = replay(args.input, with_nmr=args.with_nmr)
    else:
        import ackredit

        with ackredit.session("CAP–cAMP Cookbook"), allomt.attribution():
            result = replay(args.input, with_nmr=args.with_nmr)
            args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
