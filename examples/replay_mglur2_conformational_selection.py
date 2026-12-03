"""Evaluate a published mGluR2 population comparison against a design objective."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from math import isfinite
from pathlib import Path

from scipy.stats import t

from allomt import (
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assemble_conformational_design_evidence,
    compare_state_populations,
    select_conformational_candidates,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/mglur2_conformational_selection_protocol.json"
)


def _population(context, candidate, summary, critical_value, source):
    mean, sem = summary["mean"], summary["sem"]
    if not isfinite(sem) or sem < 0:
        raise ValueError("reported SEM must be finite and nonnegative")
    half_width = critical_value * sem
    bounds = max(0.0, mean - half_width), min(1.0, mean + half_width)
    condition = "glutamate-only reference" if candidate is None else candidate
    return StatePopulation(
        context,
        candidate,
        ThermodynamicQuantity(mean, "dimensionless", bounds),
        f"{source['doi']} | Table 3 | state 4 | {condition}",
    )


def replay(output: Path, protocol_path: Path = _PROTOCOL):
    """Write the population comparisons and decisions to a new report."""
    content = protocol_path.read_bytes()
    protocol = json.loads(content)
    context = StatePopulationContext(**protocol["context"])
    objective = ConformationalDesignObjective(
        context, (ConformationalDesignCriterion(**protocol["objective"]),)
    )
    settings = protocol["uncertainty"]
    n, confidence = settings["replicates"], settings["family_confidence"]
    if type(n) is not int or n < 2 or not 0 < confidence < 1:
        raise ValueError("supply at least two replicates and confidence in (0, 1)")
    candidate_data = protocol["candidates"]
    parameter_count = 1 + len(candidate_data)
    tail = (1 - confidence) / (2 * parameter_count)
    critical_value = float(t.isf(tail, n - 1))
    source = protocol["source"]
    reference = _population(
        context, None, protocol["reference"], critical_value, source
    )
    candidates = {}
    for candidate, scores in candidate_data.items():
        treated = _population(context, candidate, scores, critical_value, source)
        population = compare_state_populations(
            context, modulator=candidate, observations=(reference, treated)
        )
        candidates[candidate] = assemble_conformational_design_evidence(population)
    result = select_conformational_candidates(objective, candidates=candidates)
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "source": source,
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "protocol_sha256": sha256(content).hexdigest(),
        "objective_provenance": protocol["objective_provenance"],
        "uncertainty": {
            **settings,
            "parameter_count": parameter_count,
            "critical_value": critical_value,
        },
        "selection": {**asdict(result), "selected": result.selected},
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
    parser.add_argument("--protocol", type=Path, default=_PROTOCOL)
    args = parser.parse_args()
    replay(args.output, args.protocol)
