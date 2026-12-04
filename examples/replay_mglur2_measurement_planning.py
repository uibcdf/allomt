"""Replay budgeted evidence planning for the published BINA controls."""

import argparse
import json
import platform
from dataclasses import asdict, replace
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

from replay_mglur2_joint_selection import _calcium_profile, _population
from replay_mglur2_mglur3_dose_selectivity import _bina_observations, _evaluate

from allomt import (
    AllostericCandidateEvidence,
    AllostericDesignObjective,
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    MeasurementProposal,
    StatePopulationContext,
    assemble_conformational_design_evidence,
    compare_state_populations,
    identify_measurement_gaps,
    plan_measurements,
    select_allosteric_candidates,
    select_allosteric_doses,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/mglur2_measurement_planning_protocol.json"
)


def _read_input(record):
    path = _PROTOCOL.with_name(record["file"])
    content = path.read_bytes()
    if sha256(content).hexdigest() != record["sha256"]:
        raise ValueError(f"pinned input has changed: {path.name}")
    return json.loads(content)


def _plan_summary(plan):
    return {
        **asdict(plan),
        "confirmation_covered": [
            asdict(row.exposure) for row in plan.exposures if row.confirmation_covered
        ],
        "rejection_covered": [
            asdict(row.exposure) for row in plan.exposures if row.rejection_covered
        ],
    }


def _dose_holdout(dose, settings, unit):
    compound = "BINA"
    study = dose["bina"]
    objective, profiles = _evaluate(
        study, compound, dose["concentration_unit"], _bina_observations(study)
    )
    withheld_dose = settings["concentration"]
    comparator = settings["context"]
    source = profiles[comparator]
    masked = dict(profiles)
    masked[comparator] = replace(
        source,
        responses={
            key: value
            for key, value in source.responses.items()
            if key != withheld_dose
        },
    )
    selection = select_allosteric_doses({compound: masked}, objective=objective)
    gaps = identify_measurement_gaps(selection)
    (withheld,) = (
        row
        for row in gaps
        if row.context_label == comparator
        and row.exposure.concentration == withheld_dose
    )
    (uncertain,) = (row for row in gaps if row.reason == "missing_bounds")
    proposals = (
        MeasurementProposal(
            "recover_comparator_readout",
            "Recover the mGluR3 readout and bounds at the masked BINA exposure.",
            settings["recover_comparator"],
            unit,
            (withheld,),
        ),
        MeasurementProposal(
            "recover_target_uncertainty",
            "Recover legible source bounds for the mGluR2 readout at the higher BINA exposure.",
            settings["recover_target_bounds"],
            unit,
            (uncertain,),
        ),
    )
    plan = plan_measurements(
        selection, proposals=proposals, budget=settings["budget"], cost_unit=unit
    )
    restored = select_allosteric_doses({compound: profiles}, objective=objective)
    return {
        "masked_selected": selection.selected,
        "plan": _plan_summary(plan),
        "restored_selected": restored.selected,
        "restored_eligible_concentrations": restored.candidates[
            0
        ].eligible_concentrations,
    }


def _joint_selection(joint_protocol, population_protocol, critical):
    compound = "BINA"
    candidate = joint_protocol["candidates"][compound]
    probe = joint_protocol["probe"]
    probe_dose = joint_protocol["probe_concentration"]
    unit = joint_protocol["concentration_unit"]
    context = replace(
        StatePopulationContext(**population_protocol["context"]),
        probe=f"{probe} at {probe_dose} {unit}",
    )
    functional = joint_protocol["functional"]
    objective = AllostericDesignObjective(
        FunctionalDesignObjective(
            context.target,
            functional["endpoint"],
            probe,
            context.conditions,
            functional["unit"],
            unit,
            (
                FunctionalDesignCriterion(
                    "intervention_at_fixed_probe",
                    probe_dose,
                    candidate["population_dose"],
                    minimum=joint_protocol["illustrative_functional_minimum"],
                ),
            ),
        ),
        ConformationalDesignObjective(
            context,
            (ConformationalDesignCriterion(**population_protocol["objective"]),),
        ),
    )
    label = objective.modulator_label(compound)
    source = population_protocol["source"]
    observations = (
        _population(context, None, population_protocol["reference"], critical, source),
        _population(
            context,
            label,
            population_protocol["candidates"][candidate["population_record"]],
            critical,
            source,
        ),
    )
    state = assemble_conformational_design_evidence(
        compare_state_populations(context, modulator=label, observations=observations)
    )
    return select_allosteric_candidates(
        {
            compound: AllostericCandidateEvidence(
                _calcium_profile(joint_protocol, compound, candidate), state
            )
        },
        objective=objective,
    )


def _joint_plans(inputs, settings, unit):
    critical = inputs["joint_execution"]["population_uncertainty"]["critical_value"]
    selection = _joint_selection(inputs["joint"], inputs["population"], critical)
    functional, population = identify_measurement_gaps(selection)
    proposals = (
        MeasurementProposal(
            "obtain_compatible_functional_contrast",
            "Establish biological comparability and obtain the normalized functional contrast at the declared dose pair.",
            settings["functional_cost"],
            unit,
            (functional,),
        ),
        MeasurementProposal(
            "refine_occupancy_bounds",
            "Refine active-state occupancy bounds at the declared probe and modulator exposures.",
            settings["population_cost"],
            unit,
            (population,),
        ),
    )
    first = plan_measurements(
        selection, proposals=proposals, budget=settings["first_budget"], cost_unit=unit
    )
    second = plan_measurements(
        selection, proposals=proposals, budget=settings["second_budget"], cost_unit=unit
    )
    return {
        "baseline": selection.decisions[0].status,
        "one_measurement_budget": _plan_summary(first),
        "complementary_measurements_budget": _plan_summary(second),
        "conditional_decisions": {
            "one_requirement_passing": first.assess_outcomes({functional: "meets"})[
                functional.exposure
            ],
            "one_requirement_failing": first.assess_outcomes({functional: "fails"})[
                functional.exposure
            ],
            "both_requirements_passing": second.assess_outcomes(
                {functional: "meets", population: "meets"}
            )[functional.exposure],
        },
    }


def replay(output: Path):
    """Write the masked-dose and joint planning results to a new report."""
    data = _PROTOCOL.read_bytes()
    protocol = json.loads(data)
    inputs = {name: _read_input(record) for name, record in protocol["inputs"].items()}
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "protocol_sha256": sha256(data).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "inputs": protocol["inputs"],
        "cost_provenance": protocol["cost_provenance"],
        "dose_holdout": _dose_holdout(
            inputs["dose"], protocol["dose_holdout"], protocol["cost_unit"]
        ),
        "joint": _joint_plans(inputs, protocol["joint"], protocol["cost_unit"]),
        "python": platform.python_version(),
        "runtime": {name: version(name) for name in ("allomt", "scipy")},
    }
    with output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output", type=Path, help="path for the new JSON evidence report"
    )
    replay(parser.parse_args().output)
