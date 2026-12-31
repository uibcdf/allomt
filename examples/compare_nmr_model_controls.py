"""Replay analytical NMR, paired-cycle, experiment and assembly controls."""

import argparse
import json
from dataclasses import asdict, replace
from pathlib import Path

import allomt as allo


def nmr():
    context = allo.NMRShiftContext(
        "analytical control",
        "WT",
        "assigned amides in ppm",
        "common assignments; no molecular validation claim",
    )

    def row(index, shifts):
        return allo.NMRShiftProfile(
            allo.ResidueIdentity("A", str(index), "ALA"),
            tuple(None if s is None else allo.AmideShift(*s) for s in shifts),
            "constructed shifts",
        )

    projection = allo.analyze_chespa(
        context,
        reference="apo",
        activated="active",
        perturbed="perturbation",
        profiles=(
            row(1, ((8, 100), (9, 105), (8.5, 102.5))),
            row(2, ((0, 0), (1, 0), (-2, 5))),
            row(3, ((0, 0), (0, 0), (1, 1))),
        ),
    )
    correlations = allo.analyze_chesca_correlations(
        context,
        conditions=("apo", "agonist", "antagonist", "analogue"),
        profiles=(
            row(1, tuple((v, 0) for v in range(4))),
            row(2, tuple((-v, 0) for v in range(4))),
            row(3, ((1, 0),) * 4),
            row(4, ((0, 0), None, (2, 0), (3, 0))),
        ),
    )
    return {"chespa": asdict(projection), "chesca_correlations": asdict(correlations)}


def cycle(block_id, offset):
    first = allo.ResidueSubstitution(allo.ResidueIdentity("A", "1", "A"), "V")
    second = allo.ResidueSubstitution(allo.ResidueIdentity("A", "2", "G"), "S")
    variants = []
    for name, substitutions, value in (
        ("WT", (), 1),
        ("a", (first,), 2),
        ("b", (second,), 4),
        ("ab", (first, second), 7),
    ):
        assay = allo.FunctionalAssay(
            name, "binding fitness", "ligand", "exposure", "matched", "fitness"
        )
        modulation = allo.assess_functional_modulation(
            assay,
            basal=None,
            probe_only=allo.FunctionalReadout(value + offset, "fitness", block_id),
            intervention_only=None,
            combined=None,
            neutral_margin=0,
        )
        variants.append(allo.FunctionalVariant("WT", modulation, substitutions))
    return allo.MutationCycleBlock(
        block_id, *variants, "paired analytical block with common offset"
    )


def experiments():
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
            name,
            ("low", "high"),
            tuple(
                allo.MeasurementLikelihood(h.hypothesis_id, (0.5, 0.5))
                for h in hypotheses
            ),
            1,
            "slots",
            "prespecified",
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
        "analytical joint dependence",
    )
    adaptive = allo.plan_two_step_mechanism_measurements(
        plan,
        joint_likelihoods=(joint,),
        assumptions="nondestructive observations of two reporters; supplied pair dependence",
    )
    block = allo.MechanismForecastBlock(
        "one",
        plan,
        allo.MechanismObservation(
            question, "A", "low", "constructed independent test outcome"
        ),
        (1, 0),
        "forecasts frozen before this analytical observation",
    )
    scored = allo.assess_mechanism_forecasts(
        (block,), independence="one test unit; no confidence interval"
    )
    return {
        "one_step": asdict(plan),
        "two_step": asdict(adaptive),
        "forecast_quality": asdict(scored),
    }


def assembly():
    context = allo.AssemblyFunctionalContext(
        "P", "matched", "rate", "1/s", "particle_fraction", "per particle"
    )
    states = tuple(
        allo.AssemblyActivityBounds(
            allo.AssemblyState(name, (("P", n),)),
            fraction,
            activity,
            "declared shared calibration",
        )
        for name, n, fraction, activity in (
            ("monomer", 1, (0.25, 0.25), (1, 3)),
            ("dimer", 2, (0.75, 0.75), (5, 8)),
        )
    )
    reference = allo.bound_assembly_activity(
        context,
        exposures=("before",),
        states=states,
        assumptions="exhaustive state set; linear mixture",
    )
    intervention = allo.bound_assembly_activity(
        context,
        exposures=("after",),
        states=tuple(replace(s, fraction_bounds=(0.5, 0.5)) for s in states),
        assumptions="same state calibration",
    )
    return asdict(
        allo.bound_assembly_activity_contrast(
            reference,
            intervention,
            assumptions="shared per-state calibration across exposures",
        )
    )


def run():
    return {
        "kind": "analytical controls, not molecular validation",
        **nmr(),
        **experiments(),
        "replicate_epistasis": asdict(
            allo.assess_replicate_epistasis(
                (cycle("a", 100), cycle("b", -100), cycle("c", 1000)),
                response="probe_only",
                independence="three constructed independent cycles; offsets are paired within each cycle",
                neutral_margin=0.1,
            )
        ),
        "assembly_contrast": assembly(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path, required=True)
    args = parser.parse_args()
    import ackredit

    with ackredit.session("NMR and model discrimination controls"), allo.attribution():
        result = run()
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
