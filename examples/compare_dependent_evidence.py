"""Reproduce analytical NMR, observed dependent experiments and forecast controls."""

import argparse
import json
from dataclasses import asdict, replace
from pathlib import Path

import allomt as allo


def paired_shifts():
    context = allo.NMRShiftContext(
        "analytical control", "WT", "matched ppm", "no molecular validation claim"
    )
    blocks = tuple(
        allo.NMRShiftBlock(
            str(i),
            (
                allo.NMRShiftProfile(
                    allo.ResidueIdentity("A", "1", "ALA"),
                    tuple(allo.AmideShift(offset + v, 100) for v in (0, 1, 0.5)),
                    "three paired conditions",
                ),
            ),
            "independent synthetic experiment",
        )
        for i, offset in enumerate((100, -100, 1000))
    )
    return allo.assess_chespa_replicates(
        context,
        reference="apo",
        activated="active",
        perturbed="perturbed",
        blocks=blocks,
        independence="constructed independent blocks with common within-block offsets",
    )


def experiment_plan():
    question = allo.AllostericMechanismQuestion(
        "analytical target", "WT", "M", "R", "matched"
    )
    hypotheses = tuple(
        allo.AllostericHypothesis(h, h, 0.5, "declared")
        for h in ("concerted", "decoupled")
    )
    measurements = tuple(
        allo.MechanismMeasurement(
            name,
            "reporter " + name,
            ("low", "high"),
            tuple(
                allo.MeasurementLikelihood(h.hypothesis_id, (0.5, 0.5))
                for h in hypotheses
            ),
            1,
            "slots",
            "frozen",
        )
        for name in ("A", "B")
    )
    plan = allo.plan_mechanism_measurement(
        question,
        hypotheses=hypotheses,
        measurements=measurements,
        budget=2,
        cost_unit="slots",
    )
    joint = allo.JointMeasurementLikelihood(
        "A",
        "B",
        (
            allo.MeasurementLikelihood("concerted", (0.5, 0, 0, 0.5)),
            allo.MeasurementLikelihood("decoupled", (0, 0.5, 0.5, 0)),
        ),
        "explicit joint dependence",
    )
    return plan, allo.plan_two_step_mechanism_measurements(
        plan,
        joint_likelihoods=(joint,),
        assumptions="nondestructive reporters, shared question",
    )


def forecasts(template):
    blocks = []
    for p, outcomes in (
        (0.75, ("low", "low", "low", "high")),
        (0.25, ("low", "high", "high", "high")),
    ):
        m = template.candidates[0].measurement
        m = replace(
            m,
            likelihoods=tuple(
                replace(r, probabilities=(p, 1 - p)) for r in m.likelihoods
            ),
        )
        plan = allo.plan_mechanism_measurement(
            template.question,
            hypotheses=template.hypotheses,
            measurements=(m,),
            budget=1,
            cost_unit="slots",
        )
        for outcome in outcomes:
            blocks.append(
                allo.MechanismForecastBlock(
                    str(len(blocks)),
                    plan,
                    allo.MechanismObservation(
                        plan.question, "A", outcome, "constructed realized outcome"
                    ),
                    (0.5, 0.5),
                    "declared forecasts",
                )
            )
    assessment = allo.assess_mechanism_forecasts(
        blocks, independence="eight constructed independent experiments"
    )
    return allo.decompose_mechanism_forecast_quality(assessment)


def run():
    base, plan = experiment_plan()
    first = allo.MechanismObservation(base.question, "A", "low", "observed first")
    second = allo.MechanismObservation(base.question, "B", "high", "observed second")
    waiting = allo.update_two_step_mechanism_hypotheses(plan, first)
    observed = allo.update_two_step_mechanism_hypotheses(plan, first, second)
    partition = forecasts(base)
    return {
        "kind": "analytical controls, not experimental observations",
        "paired_chespa": asdict(paired_shifts()),
        "first_posterior": [h.prior_probability for h in waiting.hypotheses],
        "next_measurement": waiting.next_measurement.measurement_id,
        "joint_posterior": [h.prior_probability for h in observed.hypotheses],
        "joint_outcome_probability": observed.joint_probability,
        "update_attribution": observed.attribution,
        "forecast_partition": {
            k: v for k, v in asdict(partition).items() if k != "assessment"
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path)
    args = parser.parse_args()
    if args.bibtex is not None:
        import ackredit

        with ackredit.session("R19 dependent evidence controls"), allo.attribution():
            result = run()
            args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    else:
        with allo.attribution():
            result = run()
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
