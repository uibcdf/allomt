"""Compare geometry and mechanical site rankings on frozen family holdouts."""

import json
from pathlib import Path
from statistics import mean

from _conformer_sources import verify_digest

ROOT = Path(__file__).resolve().parents[1] / "devguide" / "validation"
PANELS = (
    (
        "heldout_design_panel.json",
        "be9063eaf5b0cb058e6c61ec6a00865a7729a3b377f21b3cdc5a992f76c641fa",
        "heldout_panel_execution.json",
        "17da9f467d59e88753e5bb747472523400aaee56062f7f5d2828f3184b70ac55",
    ),
    (
        "residue_holdout_panel.json",
        "db278c51ef9001c19c2b16d86b004719b8bd9bf7c3bb8f14866d2c26b14d6592",
        "residue_holdout_execution.json",
        "6a781ceb612706863680e934bd7f8ecd9c71f84073ad4e2f0c93a41e8c24afad",
    ),
)
METHODS = ("geometry", "functional_prs", "control_contrast")
TOP_K = 3


def read(directory=ROOT):
    cases = []
    for manifest, manifest_hash, report, report_hash in PANELS:
        verify_digest(directory / manifest, manifest_hash)
        verify_digest(directory / report, report_hash)
        plan = json.loads((directory / manifest).read_text())
        receipt = json.loads((directory / report).read_text())
        if receipt["manifest_sha256"] != manifest_hash or receipt["top_k"] != TOP_K:
            raise ValueError("unexpected comparison scope")
        entries = {entry["id"]: entry for entry in plan["cases"]}
        if set(entries) != {row["case"] for row in receipt["cases"]}:
            raise ValueError("incomplete held-out panel")
        for row in receipt["cases"]:
            entry = entries[row["case"]]
            outcomes = {k: row["outcomes"].get(k) for k in METHODS}
            ranks = {
                k: row["ranks"].get(k)
                if outcomes[k] in ("recovered", "rank_miss")
                else None
                for k in METHODS
            }
            for method, rank in ranks.items():
                if rank is not None and (rank <= TOP_K) != (
                    outcomes[method] == "recovered"
                ):
                    raise ValueError("rank and outcome disagree")
            cases.append(
                {
                    "case": row["case"],
                    "family": entry["family"],
                    "role": entry["role"],
                    "ranks": ranks,
                    "outcomes": outcomes,
                }
            )
    return cases


def paired(rows):
    """Give each family equal weight and preserve missing comparisons."""
    groups = {}
    for row in rows:
        groups.setdefault(row["family"], []).append(row["ranks"])
    complete = {
        family: [
            ranks
            for ranks in subset
            if all(rank is not None for rank in ranks.values())
        ]
        for family, subset in groups.items()
    }
    complete = {family: subset for family, subset in complete.items() if subset}
    if not complete:
        return {"families": 0, "fixed": None, "leave_one_family_out": []}

    def rate(family, method):
        return mean(ranks[method] <= TOP_K for ranks in complete[family])

    fixed = {}
    for method in METHODS:
        successes = {family: rate(family, method) for family in complete}
        reciprocal = mean(
            mean(1 / ranks[method] for ranks in subset) for subset in complete.values()
        )
        fixed[method] = {
            "family_mean_top_three": mean(successes.values()),
            "family_mean_reciprocal_rank": reciprocal,
            "paired_top_three_vs_geometry": mean(
                v - rate(f, "geometry") for f, v in successes.items()
            ),
        }
    selected = []
    for held in complete:
        training = tuple(f for f in complete if f != held)
        if not training:
            break
        selection = max(METHODS[1:], key=lambda m: mean(rate(f, m) for f in training))
        selected.append(
            {
                "family": held,
                "selected": selection,
                "top_three": rate(held, selection),
                "geometry": rate(held, "geometry"),
            }
        )
    return {
        "families": len(complete),
        "fixed": fixed,
        "leave_one_family_out": selected,
    }


def run():
    cases = read()
    return {
        "cases": cases,
        "primary": paired([row for row in cases if row["role"] == "held_out"]),
        "related_family_sensitivity": paired(cases),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
