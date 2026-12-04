"""Reproduce the GABA-A and prior mGluR tested-dose selectivity evaluations."""

import argparse
import json
import platform
from dataclasses import asdict, replace
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

from replay_mglur2_mglur3_dose_selectivity import (
    _bina_observations,
    _evaluate,
    _mni_observations,
)

from allomt import (
    AllostericDoseObjective,
    DoseSelectivityReference,
    FixedProbeDoseProfile,
    FixedProbeResponseObjective,
    FunctionalAssay,
    FunctionalReadout,
    evaluate_dose_selectivity_panel,
    select_allosteric_doses,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/dose_selectivity_panel_protocol.json"
)


def _gaba_profiles(study):
    identity = study["assay"]
    unit = study["concentration_unit"]
    doi = study["source"]["doi"]
    profiles = {}
    unquantified = []
    for compound, series in study["observations"].items():
        observed = {context: {} for context in study["receptors"]}
        for dose, contexts in series.items():
            for name, summary in contexts.items():
                if summary == "ns":
                    unquantified.append(
                        {
                            "compound": compound,
                            "concentration": float(dose),
                            "unit": unit,
                            "context": name,
                            "published_entry": summary,
                        }
                    )
                    continue
                point, error = summary
                observed[name][float(dose)] = FunctionalReadout(
                    point,
                    identity["unit"],
                    f"{doi} | Table 1 | {name}",
                    (point - error, point + error),
                )
        profiles[compound] = {
            name: FixedProbeDoseProfile(
                FunctionalAssay(receptor, intervention=compound, **identity),
                unit,
                observed[name],
            )
            for name, receptor in study["receptors"].items()
        }
    return profiles, unquantified


def _reference(case, group, objective, source):
    return DoseSelectivityReference(
        case["case_id"],
        group,
        case["compound"],
        objective,
        case["concentration"],
        case["expected"],
        source,
        case["rationale"],
    )


def _gaba_cases(study):
    targets = {
        label: FixedProbeResponseObjective(
            receptor, **study["assay"], **study["goal"][label]
        )
        for label, receptor in study["receptors"].items()
    }
    objective = AllostericDoseObjective(
        "alpha1", tuple(study["concentrations"]), study["concentration_unit"], targets
    )
    profiles, unquantified = _gaba_profiles(study)
    panel = select_allosteric_doses(profiles, objective=objective)
    doi = study["source"]["doi"]
    cases = [
        (_reference(row, "gaba_a_published_doses", objective, doi), panel)
        for row in study["cases"]
    ]
    for control in study["controls"]:
        compound, dose = control["compound"], control["concentration"]
        control_profiles, control_objective = dict(profiles[compound]), objective
        if "withheld_context" in control:
            label = control["withheld_context"]
            comparison = control_profiles[label]
            control_profiles[label] = replace(
                comparison,
                responses={
                    key: readout
                    for key, readout in comparison.responses.items()
                    if key != dose
                },
            )
        if "target_minimum" in control:
            new_goal = replace(targets["alpha1"], minimum=control["target_minimum"])
            control_objective = replace(
                objective, contexts=dict(targets, alpha1=new_goal)
            )
        report = select_allosteric_doses(
            {compound: control_profiles}, objective=control_objective
        )
        cases.append(
            (_reference(control, "gaba_a_controls", control_objective, doi), report)
        )
    return cases, unquantified


def _mglur_cases(settings):
    pinned = settings["input"]
    data = _PROTOCOL.with_name(pinned["file"]).read_bytes()
    if sha256(data).hexdigest() != pinned["sha256"]:
        raise ValueError("pinned mGluR protocol has changed")
    protocol = json.loads(data)
    builders = {"bina": _bina_observations, "mni_137": _mni_observations}
    cases = []
    for case in settings["cases"]:
        name = case["study"]
        study = protocol[name]
        objective, profiles = _evaluate(
            study,
            case["compound"],
            protocol["concentration_unit"],
            builders[name](study),
        )
        reference = _reference(
            case, f"prior_mglur_{name}", objective, study["source"]["doi"]
        )
        cases.append(
            (
                reference,
                select_allosteric_doses(
                    {case["compound"]: profiles}, objective=objective
                ),
            )
        )
    return cases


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
        "selectivity": method(summary.selectivity),
        "target_only": method(summary.target_only),
        "paired": {**asdict(summary.paired), "both_called": summary.paired.both_called},
    }


def replay(output: Path):
    """Write per-exposure evidence and paired benchmark metrics."""
    data = _PROTOCOL.read_bytes()
    protocol = json.loads(data)
    gaba_cases, unquantified = _gaba_cases(protocol["gaba_a"])
    paired_cases = [*gaba_cases, *_mglur_cases(protocol["mglur"])]
    panel = evaluate_dose_selectivity_panel(
        (reference for reference, _ in paired_cases),
        reports={reference.case_id: report for reference, report in paired_cases},
    )
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "protocol_sha256": sha256(data).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "sources": {
            "gaba_a": protocol["gaba_a"]["source"],
            "mglur_protocol": protocol["mglur"]["input"],
        },
        "gaba_a_descriptive_bounds": protocol["gaba_a"]["bounds"],
        "unquantified_observations": unquantified,
        "cases": [asdict(row) for row in panel.cases],
        "overall": _summary(panel.overall),
        "groups": {name: _summary(summary) for name, summary in panel.groups.items()},
        "python": platform.python_version(),
        "allomt_distribution_metadata": version("allomt"),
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
