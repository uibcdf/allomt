"""Evaluate two M4 modulators against one declared functional objective."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

import elastnetmt
import molsysmt
import networkx
import scipy
from replay_m4_dose_profile import _bounded_observations
from replay_m4_functional import _mechanical_evidence

import allomt
from allomt import (
    FunctionalAssay,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    assess_functional_dose_profile,
    select_functional_candidates,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/m4_functional_design_protocol.json"
)


def _comparison_inputs(protocol):
    declared = protocol["objective"]
    criteria = tuple(FunctionalDesignCriterion(**row) for row in declared["criteria"])
    assay_fields = {
        key: declared[key]
        for key in ("target", "endpoint", "probe", "conditions", "unit")
    }
    objective = FunctionalDesignObjective(
        **assay_fields,
        concentration_unit=declared["concentration_unit"],
        criteria=criteria,
    )
    pairs = tuple(
        dict.fromkeys(
            (row.probe_concentration, row.intervention_concentration)
            for row in criteria
        )
    )
    candidates = protocol["candidates"]
    confidence = protocol["uncertainty"]["family_confidence"]
    if not candidates or not 0 < confidence < 1:
        raise ValueError(
            "the interval family needs candidates and a confidence in (0, 1)"
        )
    table_confidence = 1 - (1 - confidence) / len(candidates)
    profiles = {}
    for candidate_id, candidate in candidates.items():
        assay = FunctionalAssay(
            **assay_fields,
            intervention=candidate_id,
            site_id=candidate["site_id"],
        )
        table = {
            "source": protocol["source"],
            "observations": candidate["observations"],
            "uncertainty": {"family_confidence": table_confidence},
        }
        profiles[candidate_id] = assess_functional_dose_profile(
            assay,
            observations=_bounded_observations(table, assay),
            dose_pairs=pairs,
            concentration_unit=objective.concentration_unit,
            neutral_margin=protocol["profile_neutral_margin"],
        )
    return objective, profiles


def _criterion_summary(row):
    return {
        "criterion": asdict(row.criterion),
        "status": row.status,
        "reason": row.reason,
        "change": asdict(row.change) if row.change is not None else None,
        "missing_conditions": row.missing_conditions,
    }


def main(structures: Path, output: Path, protocol_path: Path = _PROTOCOL):
    """Replay measured criteria and link each decision to a mapped site."""
    if output.exists():
        raise FileExistsError(output)
    protocol_bytes = protocol_path.read_bytes()
    protocol = json.loads(protocol_bytes)
    objective, profiles = _comparison_inputs(protocol)
    selection = select_functional_candidates(profiles, objective=objective)
    candidates = {}
    for decision in selection.decisions:
        candidate_id = decision.candidate_id
        candidate = protocol["candidates"][candidate_id]
        settings = {
            **protocol["structures"],
            "site_id": decision.assay.site_id,
            "member": candidate["member"],
            "ligand": candidate["ligand"],
        }
        candidates[candidate_id] = {
            "status": decision.status,
            "criteria": [_criterion_summary(row) for row in decision.criteria],
            "dose_profile": asdict(profiles[candidate_id]),
            "mechanical_evidence": _mechanical_evidence(structures, settings),
        }
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "source": protocol["source"],
        "protocol_sha256": sha256(protocol_bytes).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "objective": asdict(selection.objective),
        "objective_scope": protocol["objective_scope"],
        "uncertainty": protocol["uncertainty"],
        "selected": selection.selected,
        "candidates": candidates,
        "python": platform.python_version(),
        "runtime": {
            module.__name__: {
                "version": version(module.__name__),
                "origin": str(Path(module.__file__).resolve()),
            }
            for module in (allomt, elastnetmt, molsysmt, networkx, scipy)
        },
    }
    with output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "structures", type=Path, help="directory with pinned mmCIF inputs"
    )
    parser.add_argument(
        "output", type=Path, help="path for the new JSON evidence report"
    )
    parser.add_argument("--protocol", type=Path, default=_PROTOCOL)
    args = parser.parse_args()
    main(args.structures, args.output, args.protocol)
