"""Summarize saved site utility, coverage and measured end-to-end resource cost."""

import argparse
import json
from pathlib import Path

from _conformer_sources import verify_digest
from compare_family_holdouts import METHODS, TOP_K, paired, read

MANIFEST = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/predictive_planning/site-inputs.json"
)


def run(data, manifest=MANIFEST):
    plan = json.loads(manifest.read_text())
    cases, additions = read(), []
    for entry in plan["reports"]:
        path = data / entry["path"]
        verify_digest(path, entry["sha256"])
        report = json.loads(path.read_text())
        if report["protocol"]["top_k"] != TOP_K:
            raise ValueError("incompatible nomination budget")
        (row,) = report["results"]
        case = row["case"]
        if case["id"] != entry["case"] or any(c["case"] == case["id"] for c in cases):
            raise ValueError("wrong or repeated case identity")
        observed = {r["method"]: r for r in row["recovery"]["rankings"]}
        ranks = {
            method: observed[method]["best_rank"]
            if observed[method]["outcome"] in {"recovered", "rank_miss"}
            else None
            for method in METHODS
        }
        for method, rank in ranks.items():
            if rank is not None and (rank <= TOP_K) != (
                observed[method]["outcome"] == "recovered"
            ):
                raise ValueError("reported outcome disagrees with its rank")
        case_row = {
            "case": case["id"],
            "family": case["family"],
            "role": case["role"],
            "ranks": ranks,
            "outcomes": {method: observed[method]["outcome"] for method in METHODS},
        }
        ties = {}
        for method in METHODS:
            scores = row["analysis"]["scores"].get(method, {})
            values = sorted((v for v in scores.values() if v is not None), reverse=True)
            ties[method] = (
                None
                if not values
                else len(values) > TOP_K and values[TOP_K - 1] == values[TOP_K]
            )
        additions.append(
            {
                **case_row,
                "candidates": len(row["analysis"]["candidates"]),
                "cutoff_ties": ties,
                "measurement": entry["measurement"],
                "source": entry,
            }
        )
        cases.append(case_row)
    held = [r for r in cases if r["role"] == "held_out"]
    return {
        "scope": "structural recovery; retrospective fixed-method comparison, not functional allostery accuracy",
        "additional_cases": additions,
        "held_out_cases": len(held),
        "coverage": {
            method: {
                "ranked": sum(r["ranks"][method] is not None for r in held),
                "unavailable_cases": [
                    r["case"] for r in held if r["ranks"][method] is None
                ],
            }
            for method in METHODS
        },
        "paired_family_utility": paired(held),
        "cost_scope": "one Linux process per complete new case; elapsed time and peak RSS include imports and all methods, not marginal per-method timings; previous PFK timeout retained, not rerun",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.data), indent=2, allow_nan=False))
