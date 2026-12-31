"""Compare coverage and mechanism discrimination on a fully declared control."""

import argparse
import json
from dataclasses import asdict

import allomt as allo


def mechanism_plan():
    # Both hypotheses predict the same steady assay signal. A time-resolved
    # measurement can distinguish their proposed exchange responses. All
    # probabilities and costs below are synthetic design assumptions.
    question = allo.AllostericMechanismQuestion(
        "synthetic receptor",
        "WT",
        "modulator at 1 µM",
        "functional reporter",
        "same preparation, temperature and reference exposure",
    )
    hypotheses = tuple(
        allo.AllostericHypothesis(key, label, 0.5, "analytic control")
        for key, label in (
            ("population", "redistribution with unchanged exchange rate"),
            ("exchange", "faster exchange with unchanged stationary populations"),
        )
    )
    experiments = (
        allo.MechanismMeasurement(
            "steady_panel",
            "Steady endpoint on target and comparator",
            ("same_signal", "different_signal"),
            tuple(
                allo.MeasurementLikelihood(row.hypothesis_id, (0.9, 0.1))
                for row in hypotheses
            ),
            1,
            "slots",
            "synthetic observation model",
        ),
        allo.MechanismMeasurement(
            "resolved_time",
            "Exchange-sensitive target measurement",
            ("slow", "fast", "acquisition_failed"),
            (
                allo.MeasurementLikelihood("population", (0.72, 0.08, 0.2)),
                allo.MeasurementLikelihood("exchange", (0.08, 0.72, 0.2)),
            ),
            1,
            "slots",
            "80% acquisition success; 90% conditional classification accuracy",
        ),
    )
    plan = allo.plan_mechanism_measurement(
        question,
        hypotheses=hypotheses,
        measurements=experiments,
        budget=1,
        cost_unit="slots",
    )
    return plan


def run():
    plan = mechanism_plan()
    goals = {
        key: allo.FixedProbeResponseObjective(
            key,
            "signal",
            "fixed probe",
            "matched conditions",
            "AU",
            minimum=1,
        )
        for key in ("target", "comparator")
    }
    selection = allo.select_allosteric_doses(
        {
            "modulator": {
                key: allo.FixedProbeDoseProfile(
                    allo.FunctionalAssay(
                        goal.target,
                        goal.endpoint,
                        goal.probe,
                        "modulator",
                        goal.conditions,
                        goal.unit,
                    ),
                    "uM",
                    {},
                )
                for key, goal in goals.items()
            }
        },
        objective=allo.AllostericDoseObjective("target", (1,), "uM", goals),
    )
    gaps = allo.identify_measurement_gaps(selection)
    coverage = allo.plan_measurements(
        selection,
        proposals=(
            allo.MeasurementProposal(
                "steady_panel", "cover both endpoint criteria", 1, "slots", gaps
            ),
            allo.MeasurementProposal(
                "resolved_time", "include the target endpoint", 1, "slots", (gaps[0],)
            ),
        ),
        budget=1,
        cost_unit="slots",
    )
    return {
        "data_kind": "synthetic_control",
        "coverage_choice": [row.measurement_id for row in coverage.selected],
        "information_plan": asdict(plan),
        "scope": "One next measurement under declared likelihoods; neither criterion establishes the true mechanism.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    if args.bibtex:
        import ackredit

        with ackredit.session("allostery mechanism planning"), allo.attribution():
            run()
            print(ackredit.get_attribution().report("bibtex"))
    else:
        print(json.dumps(run(), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
