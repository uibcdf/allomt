"""Enumerate sampling outcomes for a three-state linkage forecast."""

import json
from itertools import accumulate
from math import comb

import allomt

STATES = (("A", 1, 4), ("B", 4, 1), ("C", 16, 16))
WEIGHTS = (3, 3, 2)
SIZES = (16, 64)
CONTEXT = allomt.BindingCycleContext(
    "three-state sampling control",
    "fixed conditions",
    allomt.ThermodynamicQuantity(300, "K"),
    "1 mol/L",
)


def forecast(counts, *, unassigned=0):
    """Evaluate the empirical distribution using the known state preferences."""
    if unassigned:
        raise ValueError("unassigned observations prevent a complete forecast")
    total = sum(counts)
    return allomt.predict_ensemble_linkage(
        CONTEXT,
        modulator="M",
        probe="P",
        states=[
            allomt.EnsembleBindingState(name, name, count / total, m, p, "synthetic")
            for (name, m, p), count in zip(STATES, counts, strict=True)
            if count
        ],
    )


def independent_draws(n):
    """Sum exact multinomial masses and quantiles of the plug-in estimate."""
    outcomes = []
    missing_state = missing_c = lower = neutral = 0
    denominator = sum(WEIGHTS) ** n
    for c in range(n + 1):
        for a in range(n - c + 1):
            b = n - c - a
            mass = comb(n, c) * comb(n - c, a) * WEIGHTS[0] ** (a + b) * WEIGHTS[2] ** c
            ratio = forecast((a, b, c)).association_ratio
            outcomes.append((ratio, mass))
            missing_state += mass if not all((a, b, c)) else 0
            missing_c += mass if not c else 0
            lower += mass if ratio < 1 else 0
            neutral += mass if ratio == 1 else 0

    outcomes.sort()
    cumulative = list(accumulate(weight for _, weight in outcomes))
    if cumulative[-1] != denominator:
        raise ArithmeticError("multinomial weights do not sum to one")

    def quantile(numerator, fraction_denominator):
        return next(
            ratio
            for (ratio, _), total in zip(outcomes, cumulative, strict=True)
            if total * fraction_denominator >= denominator * numerator
        )

    return {
        "draws": n,
        "possible_count_vectors": len(outcomes),
        "missing_any_state": missing_state / denominator,
        "missing_c": missing_c / denominator,
        "negative_linkage": lower / denominator,
        "neutral_linkage": neutral / denominator,
        "forecast_quantiles_025_500_975": [
            quantile(1, 40),
            quantile(1, 2),
            quantile(39, 40),
        ],
    }


def run():
    """Use equal total sample budgets for independent and confined samples."""
    output = {
        "states": STATES,
        "equilibrium_counts": WEIGHTS,
        "equilibrium_ratio": forecast(WEIGHTS).association_ratio,
        "comparisons": [],
    }
    for n in SIZES:
        # Four runs confined to A and B, each with identical A/B occupancy.
        each = (n // 8, n // 8, 0)
        pooled = tuple(4 * value for value in each)
        output["comparisons"].append(
            {
                "independent": independent_draws(n),
                "confined": {
                    "n_runs": 4,
                    "counts_per_run": each,
                    "pooled_ratio": forecast(pooled).association_ratio,
                    "per_run_ratio": forecast(each).association_ratio,
                    "unassigned": 0,
                    "unvisited": ["C"],
                },
            }
        )
    return output


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
