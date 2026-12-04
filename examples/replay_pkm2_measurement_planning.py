"""Plan evidence recovery for the published PKM2 assembly selection."""

import argparse
import json
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path

from replay_pkm2_assembly_selection import _selections

from allomt import (
    AssemblyFunctionalContrast,
    FunctionalReadout,
    MeasurementProposal,
    assess_assembly_function,
    identify_measurement_gaps,
    plan_measurements,
    select_assembly_candidates,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/pkm2_measurement_planning_protocol.json"
)


def _plan_summary(plan):
    return {
        "budget": plan.budget,
        "cost_unit": plan.cost_unit,
        "cost": plan.cost,
        "selected": [proposal.measurement_id for proposal in plan.selected],
        "exposures": [
            {
                "exposure": asdict(row.exposure),
                "covered": [gap.criterion.measure for gap in row.covered],
                "remaining": [gap.criterion.measure for gap in row.remaining],
                "confirmation_covered": row.confirmation_covered,
                "rejection_covered": row.rejection_covered,
            }
            for row in plan.exposures
        ],
    }


def _analytic_outcomes(selection, config, plan, gap):
    def reading(row):
        return FunctionalReadout(
            row["value"], config["unit"], config["provenance"], tuple(row["bounds"])
        )

    objective = selection.objective
    candidates = tuple(row.candidate for row in selection.decisions)
    (original,) = tuple(
        row for row in candidates if row.candidate_id == config["candidate_id"]
    )
    results = {}
    for name, treated in config["treated"].items():
        observed = AssemblyFunctionalContrast(
            objective.functional_context,
            objective.reference_exposures,
            original.treated_exposures,
            reading(config["reference"]),
            reading(treated),
        )
        assessment = assess_assembly_function(original.evidence, observed=observed)
        candidate = replace(original, evidence=assessment)
        updated = select_assembly_candidates(
            objective,
            candidates=tuple(
                candidate if row is original else row for row in candidates
            ),
        )
        (decision,) = tuple(
            row for row in updated.decisions if row.candidate is candidate
        )
        functional = next(
            row for row in decision.criteria if row.criterion == gap.criterion
        )
        hypothetical = plan.assess_outcomes({gap: functional.status})
        results[name] = {
            "observed_change": asdict(assessment.observed_change),
            "preview": hypothetical[gap.exposure],
            "reselected_status": decision.status,
            "selected": [row.candidate_id for row in updated.selected],
        }
    return results


def run(protocol_path=_PROTOCOL):
    content = protocol_path.read_bytes()
    protocol = json.loads(content)
    source = protocol["assembly_selection_input"]
    source_bytes = protocol_path.with_name(source["file"]).read_bytes()
    if sha256(source_bytes).hexdigest() != source["sha256"]:
        raise ValueError("the pinned PKM2 selection input has changed")
    _, _, selection = _selections(json.loads(source_bytes))
    gaps = identify_measurement_gaps(selection)
    unit = protocol["cost_unit"]
    proposals = tuple(
        MeasurementProposal(
            row["measurement_id"],
            row["description"],
            row["cost"],
            unit,
            tuple(
                gap
                for gap in gaps
                if gap.exposure.candidate_id == row["candidate_id"]
                and gap.criterion.measure in row["measures"]
            ),
        )
        for row in protocol["measurements"]
    )
    plans = tuple(
        plan_measurements(selection, proposals=proposals, budget=budget, cost_unit=unit)
        for budget in protocol["budgets"]
    )
    (fbp_gap,) = proposals[0].gaps
    return {
        "protocol_sha256": sha256(content).hexdigest(),
        "selection_status": {
            row.candidate.candidate_id: row.status for row in selection.decisions
        },
        "gaps": [asdict(gap) for gap in gaps],
        "plans": [_plan_summary(plan) for plan in plans],
        "analytic_function": _analytic_outcomes(
            selection, protocol["analytic_function"], plans[0], fbp_gap
        ),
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
