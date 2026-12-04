"""Score paired allosteric design decisions on published and derived checks."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from statistics import mean

from replay_mglur2_measurement_planning import _joint_selection, _read_input

from allomt import (
    AllostericCandidateEvidence,
    AllostericDesignObjective,
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    DesignDecisionReference,
    FunctionalAssay,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalReadout,
    StateKineticContext,
    StateKineticEstimate,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    assess_functional_dose_profile,
    attach_state_kinetics,
    compare_state_kinetics,
    compare_state_populations,
    evaluate_design_decision_panel,
    select_allosteric_candidates,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/joint_design_decision_panel_protocol.json"
)


def _functional_profile(study, exposed):
    probe, modulator = study["probe_concentration"], exposed["concentration"]
    unit = study["conductance_unit"]
    assay = FunctionalAssay(
        study["target"],
        "open-channel conductance",
        study["probe"],
        study["modulator"],
        study["conditions"],
        unit,
    )
    observations = []
    for dose, report in ((0, study["control"]), (modulator, exposed)):
        summary = report["conductance"]
        if summary is not None:
            point, error = summary["mean"], summary["error"]
            readout = FunctionalReadout(
                point,
                unit,
                f"{study['source']['doi']} | Figure 8 results",
                (point - error, point + error),
            )
            observations.append(FunctionalDoseReadout(probe, dose, readout))
    return assess_functional_dose_profile(
        assay,
        observations=observations,
        dose_pairs=((probe, modulator),),
        concentration_unit=study["concentration_unit"],
        neutral_margin=0.0,
    )


def _dwell_estimate(study, context, label, patch_rows):
    values = tuple(patch_rows.values())
    estimate = ThermodynamicQuantity(
        mean(values), study["dwell_unit"], (min(values), max(values))
    )
    patches = ", ".join(patch_rows)
    return StateKineticEstimate(
        context, label, estimate, f"{study['source']['doi']} | Table I | {patches}"
    )


def _p2x4_case(study, case):
    exposed = study["exposures"][case["exposure"]]
    probe, modulator = study["probe_concentration"], exposed["concentration"]
    compound = study["modulator"]
    unit = study["concentration_unit"]
    state = StatePopulationContext(
        study["target"],
        study["state"],
        study["state_definition"],
        study["conditions"],
        probe=f"{study['probe']} at {probe} {unit}",
    )
    dwell = StateKineticContext(state, "mean_dwell_time", study["dwell_definition"])
    functional_minimum = case.get(
        "conductance_minimum", study["objective"]["conductance_minimum"]
    )
    dwell_minimum = case.get("dwell_minimum_s", study["objective"]["dwell_minimum_s"])
    objective = AllostericDesignObjective(
        FunctionalDesignObjective(
            state.target,
            "open-channel conductance",
            study["probe"],
            state.conditions,
            study["conductance_unit"],
            unit,
            (
                FunctionalDesignCriterion(
                    "intervention_at_fixed_probe",
                    probe,
                    modulator,
                    minimum=functional_minimum,
                ),
            ),
        ),
        ConformationalDesignObjective(
            state,
            (
                ConformationalDesignCriterion(
                    study["dwell_unit"], minimum=dwell_minimum, kinetic_context=dwell
                ),
            ),
        ),
    )
    reference = DesignDecisionReference(
        case["case_id"],
        case["group"],
        compound,
        objective,
        case["expected"],
        study["source"]["doi"],
        case["rationale"],
    )
    label = objective.modulator_label(compound)
    observations = [
        _dwell_estimate(study, dwell, None, study["control"]["patch_open_dwell"])
    ]
    if not case.get("withhold_open_dwell", False):
        observations.append(
            _dwell_estimate(study, dwell, label, exposed["patch_open_dwell"])
        )
    kinetics = compare_state_kinetics(dwell, modulator=label, observations=observations)
    state_identity = assemble_conformational_design_evidence(
        compare_state_populations(state, modulator=label, observations=())
    )
    source = AllostericCandidateEvidence(
        _functional_profile(study, exposed),
        attach_state_kinetics(state_identity, kinetics=(kinetics,)),
    )
    return reference, select_allosteric_candidates(
        {compound: source}, objective=objective
    )


def _mglur2_case(settings):
    inputs = {name: _read_input(record) for name, record in settings["inputs"].items()}
    critical = inputs["joint_execution"]["population_uncertainty"]["critical_value"]
    selection = _joint_selection(inputs["joint"], inputs["population"], critical)
    case = settings["case"]
    reference = DesignDecisionReference(
        case["case_id"],
        case["group"],
        "BINA",
        selection.objective,
        case["expected"],
        inputs["joint"]["source"]["doi"],
        case["rationale"],
    )
    return reference, selection


def _summary(summary):
    def method(row):
        return {
            **asdict(row),
            "resolved_references": row.resolved_references,
            "calls_on_resolved_references": row.calls_on_resolved_references,
            "correct_calls": row.correct_calls,
            "false_selections": row.false_selections,
            "false_rejections": row.false_rejections,
            "coverage": row.resolved_reference_coverage,
            "agreement_among_calls": row.agreement_among_calls,
        }

    return {
        "joint": method(summary.joint),
        "functional_only": method(summary.functional_only),
        "paired": {**asdict(summary.paired), "both_called": summary.paired.both_called},
    }


def replay(output: Path):
    """Write the P2X4 and mGluR2 case evidence and panel summaries."""
    data = _PROTOCOL.read_bytes()
    protocol = json.loads(data)
    study = protocol["p2x4"]
    paired_cases = [_p2x4_case(study, case) for case in study["cases"]]
    paired_cases.append(_mglur2_case(protocol["mglur2"]))
    panel = evaluate_design_decision_panel(
        (reference for reference, _ in paired_cases),
        reports={reference.case_id: report for reference, report in paired_cases},
    )
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "protocol_sha256": sha256(data).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "sources": {
            "p2x4": study["source"],
            "mglur2": panel.cases[-1].reference.source,
        },
        "descriptive_bounds": {
            "conductance": study["conductance_bounds"],
            "dwell": study["dwell_bounds"],
        },
        "cases": [asdict(row) for row in panel.cases],
        "overall": _summary(panel.overall),
        "groups": {name: _summary(summary) for name, summary in panel.groups.items()},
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
