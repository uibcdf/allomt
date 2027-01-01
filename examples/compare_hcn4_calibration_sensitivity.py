"""Finite shared-calibration scenarios for the published HCN4 four-ligand case."""

import argparse
import copy
import json
from itertools import product
from pathlib import Path

from compare_hcn4_population_cycle import INPUT, diagnose, forecast

import allomt as allo
from allomt._references import SUBSTITUENT_POPULATIONS

PARAMETERS = (
    ("scaffold", "kd", "reported_error"),
    ("first", "kd", "reported_error"),
    ("second", "kd", "reported_error"),
    ("double", "kd", "reported_error"),
    ("calibration", "scaffold_state1_kd", "reported_error"),
    ("first", "activation", "activation_reported_error"),
    ("second", "activation", "activation_reported_error"),
    ("double", "activation", "activation_reported_error"),
)


def scenario(inputs, apo):
    predicted = forecast(inputs, apo)
    observed = (
        inputs["first"]["kd"]
        * inputs["second"]["kd"]
        / (inputs["double"]["kd"] * inputs["scaffold"]["kd"])
    )
    diagnosis = diagnose(inputs, predicted, observed)
    return {
        "apo": apo,
        "gamma_transition": predicted["gamma_transition"],
        "gamma_observed": observed,
        "gamma_fraction_explained": predicted["gamma_transition"] / observed,
        "predicted_double_activation": predicted["predicted_double_activation"],
        "state_nonadditivity": [s["state_nonadditivity"] for s in diagnosis["states"]],
    }


def sensitivity(inputs):
    rows = []
    for signs in product((-1, 1), repeat=len(PARAMETERS)):
        changed = copy.deepcopy(inputs)
        for (group, value, error), sign in zip(PARAMETERS, signs, strict=True):
            changed[group][value] += sign * inputs[group][error]
        for apo in (0.90, 0.95, 0.99):
            rows.append({"signs": signs, **scenario(changed, apo)})
    return rows


def summarize(rows):
    fields = (
        "gamma_transition",
        "gamma_observed",
        "gamma_fraction_explained",
        "predicted_double_activation",
    )
    return {
        "scenarios": len(rows),
        "sampled_extrema": {
            name: [min(r[name] for r in rows), max(r[name] for r in rows)]
            for name in fields
        },
        "sampled_state_extrema": [
            [
                min(r["state_nonadditivity"][i] for r in rows),
                max(r["state_nonadditivity"][i] for r in rows),
            ]
            for i in range(2)
        ],
        "transition_exceeds_observed": sum(
            r["gamma_transition"] > r["gamma_observed"] for r in rows
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path, required=True)
    args = parser.parse_args()
    import ackredit

    inputs = json.loads(INPUT.read_text())
    # Same methods at every grid point; avoid inflating the credit log per scenario.
    rows = sensitivity(inputs)
    with ackredit.session("HCN4 shared-calibration sensitivity"), allo.attribution():
        ackredit.register_item(**SUBSTITUENT_POPULATIONS)
        ackredit.track_item(
            SUBSTITUENT_POPULATIONS["id"],
            roles=["data_source"],
            context={"data": "Table S1 and Eq. S3", "source": str(INPUT.name)},
        )
        central = scenario(inputs, inputs["calibration"]["state1_apo_assumed"])
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    result = {
        "kind": "retrospective finite sensitivity grid, not a confidence interval or continuous-domain bound",
        "source": inputs,
        "parameters": PARAMETERS,
        "central": central,
        "summary": summarize(rows),
        "rows": rows,
        "limitations": "Each shared input has one value per scenario across every ligand. The 2^8 corners times three assumed apo populations do not assign probabilities, reconstruct unknown covariance or bound nonlinear interior extrema. Reported errors retain their original meanings. Fourth-ligand data enter diagnosis, never the transition-only forecast.",
    }
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
