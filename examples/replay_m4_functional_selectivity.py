"""Evaluate M4 modulators with objectives for two orthosteric probes."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

import scipy
from replay_m4_functional_design import _comparison_inputs, _criterion_summary

import allomt
from allomt import (
    FunctionalContext,
    FunctionalSelectivityCriterion,
    select_functional_candidates_across_contexts,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/m4_functional_selectivity_protocol.json"
)


def _read_pinned(directory, entry):
    filename = entry["file"]
    if Path(filename).name != filename:
        raise ValueError("a linked protocol or receipt must name a local file")
    contents = (directory / filename).read_bytes()
    if sha256(contents).hexdigest() != entry["sha256"]:
        raise ValueError(f"{filename} does not match the pinned SHA-256")
    return json.loads(contents)


def _probe_inputs(protocol, source):
    overall_confidence = protocol["uncertainty"]["family_confidence"]
    if not 0 < overall_confidence < 1:
        raise ValueError("family confidence must be in (0, 1)")
    common = {
        **source,
        "uncertainty": {"family_confidence": 1 - (1 - overall_confidence) / 2},
    }
    original = source["candidates"]
    alternate = protocol["acetylcholine_observations"]
    if original.keys() != alternate.keys():
        raise ValueError("the replay requires both probe tables for each candidate")
    assays = {
        "iperoxo": common,
        "acetylcholine": {
            **common,
            "objective": {**source["objective"], **protocol["acetylcholine_objective"]},
            "candidates": {
                name: {**row, "observations": alternate[name]}
                for name, row in original.items()
            },
        },
    }
    contexts = {}
    profiles = {name: {} for name in original}
    for probe, assay in assays.items():
        objective, measured = _comparison_inputs(assay)
        contexts[probe] = FunctionalContext(
            objective, protocol["normalization_ids"][probe]
        )
        for name, profile in measured.items():
            profiles[name][probe] = profile
    return contexts, profiles


def _contrast_control(protocol, contexts, profiles):
    criterion = FunctionalSelectivityCriterion(
        **protocol["incompatible_contrast_control"]
    )
    try:
        select_functional_candidates_across_contexts(
            profiles, contexts=contexts, selectivity_criteria=(criterion,)
        )
    except ValueError as error:
        if (
            str(error)
            != "a cross-context contrast requires a common calibrated response scale"
        ):
            raise
        return {"status": "incompatible_normalization", "diagnostic": str(error)}
    raise RuntimeError("the cross-context contrast accepted different calibrations")


def main(output: Path, protocol_path: Path = _PROTOCOL):
    """Replay both probe objectives and retain linked iperoxo-bound evidence."""
    if output.exists():
        raise FileExistsError(output)
    contents = protocol_path.read_bytes()
    protocol = json.loads(contents)
    source = _read_pinned(protocol_path.parent, protocol["iperoxo_protocol"])
    receipt = _read_pinned(protocol_path.parent, protocol["iperoxo_structure_receipt"])
    if receipt["protocol_sha256"] != protocol["iperoxo_protocol"]["sha256"]:
        raise ValueError(
            "the structural receipt must derive from the pinned iperoxo protocol"
        )
    contexts, profiles = _probe_inputs(protocol, source)
    selection = select_functional_candidates_across_contexts(
        profiles, contexts=contexts
    )
    candidates = {}
    for decision in selection.decisions:
        name = decision.candidate_id
        previous = receipt["candidates"][name]
        if previous["site_id"] != profiles[name]["iperoxo"].assay.site_id:
            raise ValueError(f"the structural site disagrees with candidate {name!r}")
        candidates[name] = {
            "status": decision.status,
            "missing_contexts": decision.missing_contexts,
            "contexts": {
                probe: {
                    "status": result.status,
                    "criteria": [_criterion_summary(row) for row in result.criteria],
                    "dose_profile": asdict(profiles[name][probe]),
                }
                for probe, result in decision.contexts.items()
            },
            "iperoxo_structural_evidence": {
                "site_id": previous["site_id"],
                "structures": previous["structure_evidence"],
            },
        }
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "source": source["source"],
        "protocol_sha256": sha256(contents).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "iperoxo_protocol": protocol["iperoxo_protocol"],
        "iperoxo_structure_receipt": protocol["iperoxo_structure_receipt"],
        "objective_scope": protocol["objective_scope"],
        "uncertainty": protocol["uncertainty"],
        "contexts": {name: asdict(row) for name, row in selection.contexts.items()},
        "selected": selection.selected,
        "candidates": candidates,
        "contrast_control": _contrast_control(protocol, contexts, profiles),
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
