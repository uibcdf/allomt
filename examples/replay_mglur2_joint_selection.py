"""Replay joint selection using published mGluR2 calcium and occupancy evidence."""

import argparse
import json
import platform
from dataclasses import asdict, replace
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

from replay_mglur2_conformational_selection import _population
from scipy.stats import t

from allomt import (
    AllostericCandidateEvidence,
    AllostericDesignObjective,
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    FunctionalAssay,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalReadout,
    StatePopulationContext,
    assemble_conformational_design_evidence,
    assess_functional_dose_profile,
    compare_state_populations,
    select_allosteric_candidates,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/mglur2_joint_selection_protocol.json"
)


def _calcium_profile(protocol, compound, candidate):
    settings = protocol["functional"]
    probe = protocol["probe"]
    probe_concentration = protocol["probe_concentration"]
    dose = candidate["calcium_dose"]
    source = f"{protocol['source']['doi']} | Figure 2, supplement 4"
    assay = FunctionalAssay(
        settings["target"],
        settings["endpoint"],
        probe,
        compound,
        settings["conditions"],
        settings["unit"],
    )
    axis = settings["panel_b_axis"]
    change = (axis["zero_pixel_y"] - candidate["marker_pixel_y"]) / axis[
        "pixels_per_unit_fraction"
    ]
    reference = settings["reference"]
    return assess_functional_dose_profile(
        assay,
        observations=(
            FunctionalDoseReadout(
                probe_concentration,
                0,
                FunctionalReadout(
                    reference, assay.unit, f"{source} | normalization reference"
                ),
            ),
            FunctionalDoseReadout(
                probe_concentration,
                dose,
                FunctionalReadout(
                    reference + change, assay.unit, f"{source} | digitized panel B"
                ),
            ),
        ),
        dose_pairs=((probe_concentration, dose),),
        concentration_unit=protocol["concentration_unit"],
        neutral_margin=0.0,
    )


def replay(output: Path):
    """Write the two exposure decisions and their original evidence to a new file."""
    content = _PROTOCOL.read_bytes()
    protocol = json.loads(content)
    previous = protocol["population_protocol"]
    population_content = _PROTOCOL.with_name(previous["file"]).read_bytes()
    if sha256(population_content).hexdigest() != previous["sha256"]:
        raise ValueError("the pinned population protocol has changed")
    population = json.loads(population_content)
    uncertainty = population["uncertainty"]
    parameter_count = 1 + len(population["candidates"])
    tail = (1 - uncertainty["family_confidence"]) / (2 * parameter_count)
    critical = float(t.isf(tail, uncertainty["replicates"] - 1))

    probe = protocol["probe"]
    probe_concentration = protocol["probe_concentration"]
    concentration_unit = protocol["concentration_unit"]
    context = replace(
        StatePopulationContext(**population["context"]),
        probe=f"{probe} at {probe_concentration} {concentration_unit}",
    )
    functional = protocol["functional"]
    reference = _population(
        context, None, population["reference"], critical, population["source"]
    )
    conformational_objective = ConformationalDesignObjective(
        context, (ConformationalDesignCriterion(**population["objective"]),)
    )
    decisions = {}
    for compound, candidate in protocol["candidates"].items():
        objective = AllostericDesignObjective(
            FunctionalDesignObjective(
                context.target,
                functional["endpoint"],
                probe,
                context.conditions,
                functional["unit"],
                concentration_unit,
                (
                    FunctionalDesignCriterion(
                        "intervention_at_fixed_probe",
                        probe_concentration,
                        candidate["population_dose"],
                        minimum=protocol["illustrative_functional_minimum"],
                    ),
                ),
            ),
            conformational_objective,
        )
        label = objective.modulator_label(compound)
        treated = _population(
            context,
            label,
            population["candidates"][candidate["population_record"]],
            critical,
            population["source"],
        )
        evidence = AllostericCandidateEvidence(
            _calcium_profile(protocol, compound, candidate),
            assemble_conformational_design_evidence(
                compare_state_populations(
                    context, modulator=label, observations=(reference, treated)
                )
            ),
        )
        result = select_allosteric_candidates({compound: evidence}, objective=objective)
        decisions[compound] = {**asdict(result), "selected": result.selected}
    report = {
        "case_id": protocol["case_id"],
        "source": protocol["source"],
        "protocol_sha256": sha256(content).hexdigest(),
        "population_protocol_sha256": previous["sha256"],
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "population_uncertainty": {**uncertainty, "critical_value": critical},
        "functional_digitization": functional["digitization"],
        "results": decisions,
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
