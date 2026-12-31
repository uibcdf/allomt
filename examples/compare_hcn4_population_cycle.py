"""Reproduce a transition-only HCN4 substituent forecast from three populations."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import allomt as allo
from allomt._references import SUBSTITUENT_POPULATIONS

INPUT = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/sequential_validation/hcn4-inputs.json"
)


def forecast(inputs, apo):
    beta = inputs["scaffold"]["kd"] / inputs["calibration"]["scaffold_state1_kd"]
    inactive = tuple(
        apo * (inputs[key]["activation"] * (beta - 1) + 1)
        for key in ("scaffold", "first", "second")
    )
    states = tuple(
        allo.SubstituentPopulationState(
            name,
            definition,
            *values,
            "Boulton et al. Table S1, Eq. S3; explicit apo-population assumption",
        )
        for name, definition, values in (
            ("P1", "inhibitory conformation", inactive),
            ("P2", "active conformation", tuple(1 - value for value in inactive)),
        )
    )
    context = allo.BindingCycleContext(
        inputs["target"],
        "saturated NMR at 100 micromolar protein; author's common thermodynamic calibration across assays",
        allo.ThermodynamicQuantity(inputs["nmr_temperature_K"], "K"),
        "1 mol/L",
    )
    result = allo.predict_substituent_population_linkage(
        context,
        scaffold="cAMP",
        first_substitution="adenine to guanine",
        second_substitution="Rp phosphorothioate",
        states=states,
        assumptions=f"two-state fast exchange; within-state binding additivity; x1,apo={apo}; beta from WT/707X state-1 scaffold calibration; fourth outcome unused",
    )
    predicted_p1 = dict(result.double_substituted)["P1"]
    predicted_activation = (1 - predicted_p1 / apo) / (1 - beta)
    predicted_kd = (
        inputs["first"]["kd"]
        * inputs["second"]["kd"]
        / (inputs["scaffold"]["kd"] * result.nonadditivity_ratio)
    )
    return {
        "assumed_state1_apo": apo,
        "beta": beta,
        "populations": [asdict(row) for row in states],
        "gamma_transition": result.nonadditivity_ratio,
        "predicted_double_kd_micromolar": predicted_kd,
        "predicted_double_activation": predicted_activation,
        "attribution": result.attribution,
    }


def compare(inputs):
    predicted = forecast(inputs, inputs["calibration"]["state1_apo_assumed"])
    measured_gamma = (
        inputs["first"]["kd"]
        * inputs["second"]["kd"]
        / (inputs["double"]["kd"] * inputs["scaffold"]["kd"])
    )
    return {
        "kind": inputs["kind"],
        "forecast": predicted,
        "comparison": {
            "gamma_from_affinities": measured_gamma,
            "observed_double_kd_micromolar": inputs["double"]["kd"],
            "observed_double_activation": inputs["double"]["activation"],
            "gamma_fraction_explained": predicted["gamma_transition"] / measured_gamma,
        },
        "state_specific_diagnosis": diagnose(inputs, predicted, measured_gamma),
        "sensitivity": [forecast(inputs, apo) for apo in (0.90, 0.95, 0.99)],
        "limitations": inputs["limitations"],
    }


def diagnose(inputs, forecast_result, observed_gamma):
    """Use the fourth response only in this explicitly retrospective diagnosis."""
    states = tuple(
        allo.SubstituentPopulationState(**row) for row in forecast_result["populations"]
    )
    prediction = allo.predict_substituent_population_linkage(
        allo.BindingCycleContext(
            inputs["target"],
            "saturated NMR; author's common thermodynamic calibration across assays",
            allo.ThermodynamicQuantity(inputs["nmr_temperature_K"], "K"),
            "1 mol/L",
        ),
        scaffold="cAMP",
        first_substitution="adenine to guanine",
        second_substitution="Rp phosphorothioate",
        states=states,
        assumptions="same restricted transition-only model as the separate three-population forecast",
    )
    apo = forecast_result["assumed_state1_apo"]
    x1 = apo * (inputs["double"]["activation"] * (forecast_result["beta"] - 1) + 1)
    result = allo.decompose_substituent_nonadditivity(
        prediction,
        observed_nonadditivity=observed_gamma,
        observed_double=(("P1", x1), ("P2", 1 - x1)),
        provenance="Boulton et al. Table S1; observed fourth saturated-ligand response with same Eq. S3 calibration; original population and cross-assay assumptions retained",
    )
    return asdict(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path, required=True)
    args = parser.parse_args()
    import ackredit

    with ackredit.session("HCN4 transition-only nonadditivity"), allo.attribution():
        inputs = json.loads(INPUT.read_text())
        ackredit.register_item(**SUBSTITUENT_POPULATIONS)
        ackredit.track_item(
            SUBSTITUENT_POPULATIONS["id"],
            roles=["data_source", "scientific_criterion"],
            context={
                "data": "Table S1, Sections S1-S3; no spectra or competition curves refitted",
                "calibration": "reported WT/state-1 scaffold affinities and Eq. S3",
            },
        )
        result = compare(inputs)
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
