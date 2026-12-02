"""Replay paired mini-G recruitment effects and a four-arm analytic control."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from math import sqrt
from pathlib import Path
from statistics import fmean, stdev

import scipy
from scipy.stats import t

import allomt
from allomt import (
    FunctionalAssay,
    FunctionalContext,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    FunctionalDoseReadout,
    FunctionalExperiment,
    FunctionalReadout,
    assess_paired_functional_dose_profile,
    assess_paired_functional_modulation,
    select_functional_candidates_across_contexts,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/ntsr1_paired_functional_protocol.json"
)


def _student_bounds(values, alpha):
    estimate = fmean(values)
    standard_error = stdev(values) / sqrt(len(values))
    radius = float(t.isf(alpha / 2, len(values) - 1)) * standard_error
    return estimate - radius, estimate + radius


def _dose_readings(protocol, context, assay):
    probe, intervention = protocol["dose_pair"]
    doses = {
        "basal": (0, 0),
        "probe_only": (probe, 0),
        "intervention_only": (0, intervention),
        "combined": (probe, intervention),
    }
    measured = {}
    for identifier, arms in context["experiments"].items():
        baseline = fmean(value for _, value in arms["basal"])
        reference = fmean(value for _, value in arms["probe_only"]) - baseline
        if reference == 0:
            raise ValueError(f"zero NT-only response reference for {identifier!r}")
        measured[identifier] = [
            FunctionalDoseReadout(
                *doses[arm],
                FunctionalReadout(
                    100 * (value - baseline) / reference,
                    assay.unit,
                    f"{protocol['source']['workbook']} | {context['sheet']} | {cell}",
                ),
            )
            for arm, rows in arms.items()
            for cell, value in rows
        ]
    return measured


def _ntsr1_profiles(protocol):
    contexts, profiles = {}, {}
    raw_contexts = protocol["contexts"]
    settings = protocol["uncertainty"]
    confidence = settings["family_confidence"]
    if not 0 < confidence < 1:
        raise ValueError("family confidence must be in (0, 1)")
    per_context_alpha = (1 - confidence) / len(raw_contexts)

    def estimate(effect, values):
        if effect == settings["effect"]:
            return _student_bounds(values, per_context_alpha)
        return None

    for label, source in raw_contexts.items():
        assay = FunctionalAssay(**protocol["assay"], endpoint=f"{label} recruitment")
        criterion = FunctionalDesignCriterion(
            settings["effect"], *protocol["dose_pair"], **source["thresholds"]
        )
        objective = FunctionalDesignObjective(
            target=assay.target,
            endpoint=assay.endpoint,
            probe=assay.probe,
            conditions=assay.conditions,
            unit=assay.unit,
            concentration_unit=protocol["concentration_unit"],
            criteria=(criterion,),
        )
        contexts[label] = FunctionalContext(
            objective, normalization_id=f"{label} within-experiment NT-only reference"
        )
        profiles[label] = assess_paired_functional_dose_profile(
            assay,
            experiments=_dose_readings(protocol, source, assay),
            dose_pairs=(tuple(protocol["dose_pair"]),),
            concentration_unit=objective.concentration_unit,
            neutral_margin=protocol["neutral_margin"],
            estimate_bounds=estimate,
        )
    return contexts, profiles


def _four_arm_control():
    assay = FunctionalAssay(
        "analytic system",
        "additive signal",
        "probe",
        "modulator",
        "four arms in each independent block",
        "signal units",
    )
    experiments = []
    for identifier, baseline in (("A", 0), ("B", 40), ("C", 100)):
        readings = tuple(
            (
                FunctionalReadout(
                    baseline + increment, assay.unit, f"analytic {identifier} {arm}"
                ),
            )
            for arm, increment in (
                ("basal", 0),
                ("probe only", 10),
                ("intervention only", 3),
                ("combined", 19),
            )
        )
        experiments.append(FunctionalExperiment(identifier, *readings))
    result = assess_paired_functional_modulation(
        assay,
        experiments=experiments,
        neutral_margin=1,
        estimate_bounds=lambda _, values: _student_bounds(values, 0.05),
    )
    return {
        "net_modulation": asdict(result.effects["modulation"]),
        "effect_at_fixed_probe": asdict(result.effects["intervention_at_fixed_probe"]),
        "modulation_direction": result.direction,
    }


def main(output: Path, protocol_path: Path = _PROTOCOL):
    """Write context decisions, paired observations and net-modulation coverage."""
    if output.exists():
        raise FileExistsError(output)
    protocol_bytes = protocol_path.read_bytes()
    protocol = json.loads(protocol_bytes)
    contexts, profiles = _ntsr1_profiles(protocol)
    selection = select_functional_candidates_across_contexts(
        {protocol["assay"]["intervention"]: profiles}, contexts=contexts
    )
    (candidate,) = selection.decisions
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "source": protocol["source"],
        "protocol_sha256": sha256(protocol_bytes).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "objective_scope": protocol["objective_scope"],
        "uncertainty": protocol["uncertainty"],
        "contexts": {name: asdict(context) for name, context in contexts.items()},
        "selected": selection.selected,
        "candidate": asdict(candidate),
        "net_modulation": {
            name: asdict(profile.comparisons[0].result.effects["modulation"])
            for name, profile in profiles.items()
        },
        "four_arm_control": _four_arm_control(),
        "python": platform.python_version(),
        "runtime": {
            module.__name__: {
                "version": version(module.__name__),
                "origin": str(Path(module.__file__).resolve()),
            }
            for module in (allomt, scipy)
        },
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
    main(args.output, args.protocol)
