"""Replay reported BINA and MNI-137 dose decisions on two mGlu receptors."""

import argparse
import json
import platform
from dataclasses import asdict, replace
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from statistics import mean

from allomt import (
    AllostericDoseObjective,
    FixedProbeDoseProfile,
    FixedProbeResponseObjective,
    FunctionalAssay,
    FunctionalReadout,
    select_allosteric_doses,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/mglur2_mglur3_dose_selectivity_protocol.json"
)


def _evaluate(study, compound, unit, responses):
    assay = study["assay"]
    doses = tuple(responses["mGluR2"])
    contexts = {
        receptor: FixedProbeResponseObjective(receptor, **assay, **criteria)
        for receptor, criteria in study["objective"].items()
    }
    objective = AllostericDoseObjective("mGluR2", doses, unit, contexts)
    profiles = {
        receptor: FixedProbeDoseProfile(
            FunctionalAssay(receptor, intervention=compound, **assay),
            unit,
            values,
        )
        for receptor, values in responses.items()
    }
    return objective, profiles


def _summarize(compound, objective, profiles):
    report = select_allosteric_doses({compound: profiles}, objective=objective)
    (candidate,) = report.candidates
    return {
        **asdict(report),
        "selected": report.selected,
        "eligible_concentrations": candidate.eligible_concentrations,
    }


def _bina_observations(study):
    axis = study["axis"]
    source = study["source"]
    unit = study["assay"]["unit"]
    receptors = study["objective"]
    observation = {receptor: {} for receptor in receptors}
    for point in study["points"]:
        log_molar = (
            axis["x_log10_molar_reference"]
            + (point["x"] - axis["x_reference"]) / axis["x_pixels_per_decade"]
        )
        significant_figures = axis["dose_significant_figures"]
        dose = float(f"{10 ** (log_molar + 6):.{significant_figures}g}")
        for receptor in receptors:
            values = point[receptor]
            value = (axis["y_zero"] - values["y"]) / axis["y_pixels_per_percent"]
            bounds = None
            if values["edges"] is not None:
                top, bottom = values["edges"]
                pad = axis["y_edge_allowance"]
                bounds = (
                    (axis["y_zero"] - bottom - pad) / axis["y_pixels_per_percent"],
                    (axis["y_zero"] - top + pad) / axis["y_pixels_per_percent"],
                )
            observation[receptor][dose] = FunctionalReadout(
                value, unit, f"{source['doi']} | Figure 1C | digitized marker", bounds
            )
    return observation


def _mni_observations(study):
    source = study["source"]
    return {
        receptor: {
            study["dose"]: FunctionalReadout(
                mean(values),
                study["assay"]["unit"],
                f"{source['doi']} | {source['location']}",
                (min(values), max(values)),
            )
        }
        for receptor, values in study["values"].items()
    }


def replay(output: Path):
    """Write the independent published examples and the missing-point control."""
    content = _PROTOCOL.read_bytes()
    protocol = json.loads(content)
    unit = protocol["concentration_unit"]
    bina = protocol["bina"]
    bina_goal, bina_profiles = _evaluate(bina, "BINA", unit, _bina_observations(bina))
    mni = protocol["mni_137"]
    mni_goal, mni_profiles = _evaluate(mni, "MNI-137", unit, _mni_observations(mni))

    comparator = bina_profiles["mGluR3"]
    partial = dict(bina_profiles)
    partial["mGluR3"] = replace(
        comparator,
        responses={
            dose: readout
            for dose, readout in comparator.responses.items()
            if dose != bina_goal.concentrations[1]
        },
    )
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "sources": {name: protocol[name]["source"] for name in ("bina", "mni_137")},
        "protocol_sha256": sha256(content).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "python": platform.python_version(),
        "allomt_distribution_metadata": version("allomt"),
        "bina": _summarize("BINA", bina_goal, bina_profiles),
        "mni_137": _summarize("MNI-137", mni_goal, mni_profiles),
        "missing_comparator_point": _summarize("BINA", bina_goal, partial),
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
