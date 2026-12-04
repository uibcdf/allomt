"""Select interventions using the published PKM2 gradient source data."""

import argparse
import json
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path
from statistics import mean

from allomt import (
    AssemblyDesignCandidate,
    AssemblyDesignCriterion,
    AssemblyDesignObjective,
    AssemblyDistribution,
    AssemblyDistributionContext,
    AssemblyFraction,
    AssemblyFunctionalContext,
    AssemblyState,
    ThermodynamicQuantity,
    compare_assembly_distributions,
    select_assembly_candidates,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/pkm2_assembly_selection_protocol.json"
)
_TETRAMER = "tetramer_enriched"
_UNIT = "dimensionless"


def _summarize(row, context, source):
    shares = []
    for replicate in row["replicates"]:
        light = float(replicate["light_signal"])
        heavy = float(replicate["tetramer_region_signal"])
        shares.append(heavy / (light + heavy))
    fraction = AssemblyFraction(
        _TETRAMER,
        ThermodynamicQuantity(mean(shares), _UNIT, (min(shares), max(shares))),
    )
    provenance = f"{source} | {row['source_condition']} | {len(shares)} profiles"
    return AssemblyDistribution(
        context, tuple(row["exposures"]), (fraction,), provenance
    )


def _summary(selection):
    return {
        "selected": [
            {
                "candidate_id": candidate.candidate_id,
                "exposures": candidate.treated_exposures,
            }
            for candidate in selection.selected
        ],
        "decisions": [
            {
                "candidate_id": row.candidate.candidate_id,
                "exposures": row.candidate.treated_exposures,
                "status": row.status,
                "evidence_match": asdict(row.evidence_match),
                "criteria": [asdict(criterion) for criterion in row.criteria],
            }
            for row in selection.decisions
        ],
    }


def _selections(protocol):
    study = protocol["study"]
    context = AssemblyDistributionContext(
        study["target"],
        (AssemblyState(_TETRAMER, (("PKM2", 4),)),),
        study["conditions"],
        study["basis"],
        study["normalization"],
    )
    distributions = {
        key: _summarize(row, context, f"{study['doi']} | {study['panel']}")
        for key, row in protocol["conditions"].items()
    }
    reference = distributions["vehicle"]
    exposures = tuple(
        AssemblyDesignCandidate(
            key, row.exposures, compare_assembly_distributions(reference, row)
        )
        for key, row in distributions.items()
        if key != "vehicle"
    )
    thresholds = protocol["objective"]
    criteria = (
        AssemblyDesignCriterion(
            "fraction",
            _UNIT,
            minimum=thresholds["minimum_fraction"],
            assembly_id=_TETRAMER,
        ),
        AssemblyDesignCriterion(
            "shift", _UNIT, minimum=thresholds["minimum_shift"], assembly_id=_TETRAMER
        ),
    )
    objective = AssemblyDesignObjective(context, reference.exposures, criteria)
    joint = AssemblyDesignObjective(
        context,
        reference.exposures,
        (*criteria, AssemblyDesignCriterion("observed_change", "1/s", minimum=0.0)),
        AssemblyFunctionalContext(
            context.target,
            context.conditions,
            "additive turnover per PKM2 subunit",
            "1/s",
            "subunit_fraction",
            "total PKM2 subunit pool",
        ),
    )
    return (
        distributions,
        select_assembly_candidates(objective, candidates=exposures),
        select_assembly_candidates(joint, candidates=exposures),
    )


def run(protocol_path=_PROTOCOL):
    content = protocol_path.read_bytes()
    protocol = json.loads(content)
    distributions, assembly_only, joint = _selections(protocol)
    return {
        "protocol_sha256": sha256(content).hexdigest(),
        "study": protocol["study"],
        "distributions": {key: asdict(row) for key, row in distributions.items()},
        "assembly_only": _summary(assembly_only),
        "joint": _summary(joint),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, help="Save the deterministic JSON report."
    )
    output = parser.parse_args().output
    report = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if output is None:
        print(report, end="")
    else:
        output.write_text(report, encoding="utf-8")


if __name__ == "__main__":
    main()
