"""Replay sequential inference, support gates and bounded ensemble controls."""

import argparse
import json
from dataclasses import asdict, replace
from pathlib import Path

from _conformer_sources import credit_software
from compare_cards import PENTALANINE, controls, peptide_segment
from plan_mechanism_measurement import mechanism_plan

import allomt as allo


def run(peptide=None):
    plan = mechanism_plan()
    observations = {}
    for outcome in ("slow", "fast", "acquisition_failed"):
        result = allo.update_mechanism_hypotheses(
            plan,
            allo.MechanismObservation(
                plan.question, "resolved_time", outcome, "synthetic observed outcome"
            ),
        )
        observations[outcome] = {
            "status": result.status,
            "predictive_probability": result.predictive_probability,
            "posterior": [h.prior_probability for h in result.hypotheses],
        }
    scenarios = []
    for prior in (0.2, 0.5, 0.8):
        hypotheses = tuple(
            replace(h, prior_probability=p)
            for h, p in zip(plan.hypotheses, (prior, 1 - prior), strict=True)
        )
        candidate = allo.plan_mechanism_measurement(
            plan.question,
            hypotheses=hypotheses,
            measurements=tuple(row.measurement for row in plan.candidates),
            budget=1,
            cost_unit="slots",
        )
        scenarios.append(
            allo.MechanismPlanningScenario(
                f"population-prior-{prior}", candidate, "declared prior sensitivity"
            )
        )
    robust = allo.assess_mechanism_planning_robustness(scenarios)
    synthetic = controls()
    gate = allo.assess_cards_eligibility(
        (synthetic["offset bursts"], synthetic["synchronous bursts"]),
        first="A",
        second="B",
        minimum_regime_frames=25,
    )
    cards = {
        "synthetic": {
            "status": gate.status,
            "support": [asdict(row) for row in gate.support],
        }
    }
    if peptide is not None:
        trajectory = peptide_segment(peptide)
        for stride in (1, 2):
            sampled = replace(
                trajectory,
                frame_indices=trajectory.frame_indices[::stride],
                frame_interval=replace(
                    trajectory.frame_interval,
                    value=stride * trajectory.frame_interval.value,
                ),
                dihedrals=tuple(
                    replace(d, angles=d.angles[::stride]) for d in trajectory.dihedrals
                ),
            )
            analysis = allo.analyze_cards((sampled,))
            reports = []
            for pair in analysis.pairs:
                result = allo.assess_cards_eligibility(
                    (analysis,),
                    first=pair.first,
                    second=pair.second,
                    minimum_regime_frames=25,
                )
                reports.append(
                    {
                        "first": pair.first,
                        "second": pair.second,
                        "status": result.status,
                        "support": [asdict(row) for row in result.support],
                    }
                )
            cards[str(stride)] = {
                "frame_interval_ps": sampled.frame_interval.value,
                "frames": len(sampled.frame_indices),
                "pairs": reports,
            }
    context = allo.BindingCycleContext(
        "synthetic receptor",
        "equilibrium",
        allo.ThermodynamicQuantity(300, "K"),
        "1 mol/L",
    )
    linkage = allo.predict_population_linkage(
        context,
        modulator="M",
        probe="R",
        states=(
            allo.BindingPopulationState(
                "A", "x<0", 0.75, 0.25, 0.5, "analytical population"
            ),
            allo.BindingPopulationState(
                "B", "x>=0", 0.25, 0.75, 0.5, "analytical population"
            ),
        ),
        assumptions="exhaustive equilibrium states; independent noncompeting binding within state",
    )
    activity_context = allo.AssemblyFunctionalContext(
        "synthetic receptor",
        "matched",
        "activity",
        "1/s",
        "particle_fraction",
        "per total particle",
    )
    states = (
        allo.AssemblyActivityBounds(
            allo.AssemblyState("monomer", (("A", 1),)),
            (0.2, 0.6),
            (1, 2),
            "analytic intervals",
        ),
        allo.AssemblyActivityBounds(
            allo.AssemblyState("dimer", (("A", 2),)),
            (0.4, 0.8),
            (4, 6),
            "analytic intervals",
        ),
    )
    bounded = allo.bound_assembly_activity(
        activity_context,
        exposures=("M",),
        states=states,
        assumptions="exhaustive states; interval box and simplex constraints; invariant linear activities",
    )
    missing = allo.bound_assembly_activity(
        activity_context,
        exposures=("M",),
        states=(states[0], replace(states[1], activity_bounds=None)),
        assumptions=bounded.assumptions,
    )
    return {
        "kind": "analytical controls plus optional saved pentalanine trajectory",
        "observations": observations,
        "planning": {
            "stable": robust.stable_choice,
            "choice": robust.selected_measurement_id,
            "candidates": [asdict(row) for row in robust.candidates],
        },
        "cards": cards,
        "linkage": {"ratio": linkage.association_ratio, "both": linkage.both},
        "assembly": {"bounded": asdict(bounded), "missing": asdict(missing)},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pentalanine", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--bibtex", required=True, type=Path)
    args = parser.parse_args()
    import ackredit

    with ackredit.session("sequential allostery controls"), allo.attribution():
        result = run(args.pentalanine)
        if args.pentalanine is not None:
            import molsysmt
            import numpy
            from molsysmt import pyunitwizard

            for name, module in (
                ("molsysmt", molsysmt),
                ("pyunitwizard", pyunitwizard),
                ("numpy", numpy),
            ):
                credit_software(
                    ackredit,
                    name,
                    module.__version__,
                    "saved pentalanine representation, time and dihedral geometry",
                )
            dataset_id = f"dataset:sha256:{PENTALANINE}"
            ackredit.register_item(
                id=dataset_id,
                type="dataset",
                title="Saved capped-pentalanine trajectory distributed with MolSysMT",
                url="https://github.com/uibcdf/molsysmt/blob/main/molsysmt/data/h5/traj_pentalanine.h5",
                version=PENTALANINE,
            )
            ackredit.track_item(
                dataset_id,
                roles=["data_source"],
                context={
                    "sha256": PENTALANINE,
                    "scope": "saved trajectory; no new dynamics simulation",
                },
            )
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
