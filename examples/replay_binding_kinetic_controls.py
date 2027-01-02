"""Contrast reported binding phases, equilibrium signs and delay choice."""

import argparse
import json
from dataclasses import asdict
from math import exp, isclose
from pathlib import Path

import allomt as allo
from allomt._ackredit import record

DATA = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/binding_kinetic_evidence/published_controls.json"
)
PSG = {
    "id": "doi:10.1074/jbc.ra119.011050",
    "doi": "10.1074/jbc.RA119.011050",
    "type": "article",
    "title": "Functional interplay between protein domains in a supramodular structure involving the postsynaptic density protein PSD-95",
    "authors": ["Laursen, Louise", "Karlsson, Elin", "Gianni, Stefano", "Jemth, Per"],
    "year": 2020,
    "journal": "Journal of Biological Chemistry",
}
M2 = {
    "id": "doi:10.1073/pnas.1612353113",
    "doi": "10.1073/pnas.1612353113",
    "type": "article",
    "title": "Accelerated structure-based design of chemically diverse allosteric modulators of a muscarinic G protein-coupled receptor",
    "authors": [
        "Miao, Yinglong",
        "Goldfeld, Dahlia Anne",
        "Moo, Ee Von",
        "Sexton, Patrick M.",
        "Christopoulos, Arthur",
        "McCammon, J. Andrew",
        "Valant, Celine",
    ],
    "year": 2016,
    "journal": "Proceedings of the National Academy of Sciences",
}


def psg_case(data):
    """Carry phase assignments and amplitudes without imposing an elementary mechanism."""
    on = data["association_molar_inverse_per_second"]
    off = data["apparent_dissociation_per_second"]
    amplitudes = data["apparent_displacement_signal_amplitudes"]
    if not isclose(sum(amplitudes), 1.0):
        raise ValueError("expected normalized displacement signal amplitudes")
    slope = sum(a * rate for a, rate in zip(amplitudes, off, strict=True))
    delays = (0, 1, 5, 10)
    return {
        "reported": data,
        "apparent_kd_micromolar_by_assignment": {
            "like_speed_phases": [1e6 * k / a for k, a in zip(off, on, strict=True)],
            "crossed_phases": [
                1e6 * k / a for k, a in zip(reversed(off), on, strict=True)
            ],
        },
        "displacement_signal_at_illustrative_delays": [
            {
                "delay_s": t,
                "two_phase_signal": sum(
                    a * exp(-rate * t) for a, rate in zip(amplitudes, off, strict=True)
                ),
                "initial_slope_matched_single_phase": exp(-slope * t),
            }
            for t in delays
        ],
        "scope": "apparent phase ratios; reference calorimetry has a different temperature; signal amplitudes are not state populations",
        "attribution": record(
            "psg_binding_phase_comparison",
            (PSG, "apparent rate pairing and biexponential displacement signal"),
            sources=(PSG,),
        ),
    }


def m2_case(data):
    """Count agreement of the 'slower means stronger' rule on the reported subset."""
    counts = data["reported_equilibrium_cooperativity_counts"]
    selected = data["selected_slower_dissociation"]
    if selected <= 0 or sum(counts.values()) != selected:
        raise ValueError(
            "the reported equilibrium categories must cover the selected subset"
        )
    return {
        "reported": data,
        "kinetic_proxy": "predict positive equilibrium cooperativity for all slower-off candidates",
        "agreement_count": counts["positive"],
        "contradiction_count": counts["negative"],
        "neutral_count": counts["neutral"],
        "agreement_fraction_in_selected_subset": counts["positive"] / selected,
        "attribution": record("m2_off_rate_proxy_control", sources=(M2,)),
    }


def delay_case():
    """Design a single Bernoulli readout for two constructed equal-Kd models."""
    context = allo.BindingCycleContext(
        "analytic receptor",
        "one elementary step and constant free ligand",
        allo.ThermodynamicQuantity(298.15, "K"),
        "1 mol/L",
    )
    models = tuple(
        allo.BindingRateObservation(
            context,
            "L",
            name,
            allo.ThermodynamicQuantity(on, "L/(mol*s)"),
            allo.ThermodynamicQuantity(off, "1/s"),
            "constructed equal-affinity model",
        )
        for name, on, off in (("fast", 1e6, 1.0), ("slow", 1e5, 0.1))
    )
    hypotheses = tuple(
        allo.AllostericHypothesis(
            row.condition, row.condition + " rates", 0.5, row.provenance
        )
        for row in models
    )
    question = allo.AllostericMechanismQuestion(
        context.target,
        "one binding site",
        "tenfold rate scaling",
        "one binary bound/unbound observation",
        context.conditions,
    )
    probabilities = {"equilibrium_at_kd": [0.5, 0.5]}
    for t in (0.1, 0.5, 1, 2, 5, 10):
        probabilities[f"washout_{t:g}s"] = [
            allo.predict_binding_fraction(
                row,
                free_ligand=allo.ThermodynamicQuantity(0, "mol/L"),
                initial_fraction=1,
                delay=allo.ThermodynamicQuantity(t, "s"),
            ).fraction.value
            for row in models
        ]
    measures = tuple(
        allo.MechanismMeasurement(
            name,
            name.replace("_", " "),
            ("bound", "unbound"),
            tuple(
                allo.MeasurementLikelihood(row.condition, (p, 1 - p))
                for row, p in zip(models, values, strict=True)
            ),
            1,
            "readout",
            "analytic Bernoulli probabilities under constant rates",
        )
        for name, values in probabilities.items()
    )
    plan = allo.plan_mechanism_measurement(
        question,
        hypotheses=hypotheses,
        measurements=measures,
        budget=1,
        cost_unit="readout",
    )
    return {
        "parameters": [asdict(row) for row in models],
        "probabilities_bound": probabilities,
        "plan": asdict(plan),
    }


def run():
    data = json.loads(DATA.read_text())
    return {
        "psg": psg_case(data["psg"]),
        "m2": m2_case(data["m2"]),
        "measurement_choice": delay_case(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path)
    args = parser.parse_args()
    if args.bibtex is None:
        report = run()
    else:
        import ackredit

        with ackredit.session("Kinetic binding evidence controls"), allo.attribution():
            report = run()
            args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
