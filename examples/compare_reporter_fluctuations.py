"""Which changes in a remote reporter can produce the same marginal variance?"""

import argparse
from dataclasses import dataclass
from itertools import product
from statistics import mean, pvariance

import compare_mechanism_controls as controls

from allomt import (
    StatePopulation,
    StateReporterMoments,
    ThermodynamicQuantity,
    decompose_reporter_fluctuations,
)


@dataclass(frozen=True)
class Condition:
    """State B fraction followed by conditional moments in A, B order."""

    fraction_b: float
    centers: tuple[float, float]
    variances: tuple[float, float]


def _compare(before, after):
    observations = []
    for modulator, condition in ((None, before), ("M", after)):
        b = condition.fraction_b
        for state, p, center, variance in zip(
            (controls.A, controls.B),
            (1 - b, b),
            condition.centers,
            condition.variances,
            strict=True,
        ):
            population = StatePopulation(
                state,
                modulator,
                ThermodynamicQuantity(p, "dimensionless"),
                "analytical state fraction",
            )
            observations.append(
                StateReporterMoments(
                    population,
                    "remote displacement / fixed reference length",
                    center,
                    variance,
                    "analytical conditional moments",
                )
            )
    return decompose_reporter_fluctuations(modulator="M", observations=observations)


def _independent_reporter(row):
    # For the original controls, the fluctuation reporter has the same
    # conditional distribution in both states, even when B becomes more common.
    center, variance = mean(row.fluctuations), pvariance(row.fluctuations)
    return Condition(row.stationary_b, (center, center), (variance, variance))


def run():
    """Revisit five controls, then vary the state dependence of the reporter."""
    reference = _independent_reporter(controls.REFERENCE)
    results = {
        name: _compare(reference, _independent_reporter(row))
        for name, row in controls.OBSERVED.items()
    }
    results["redistribution"] = _compare(
        Condition(1 / 8, (0, 0), (0.5, 4.5)),
        Condition(7 / 8, (0, 0), (0.5, 4.5)),
    )
    results["separation"] = _compare(
        Condition(0.5, (-1, 1), (0, 0)),
        Condition(0.5, (-2, 2), (0, 0)),
    )
    results["cancellation"] = _compare(
        Condition(0.5, (-1, 1), (3, 3)),
        Condition(0.5, (-2, 2), (0, 0)),
    )
    results["mixed"] = _compare(
        Condition(0.25, (0, 2), (1, 1)),
        Condition(0.75, (0, 4), (1, 5)),
    )
    return results


def paired_control():
    """Enumerate the 64 whole-pair label assignments for six fixed blocks."""
    differences = []
    for block in range(1, 7):
        before = Condition(0.5, (-block, block), (1, 1))
        after = Condition(0.5, (-block, block), (1 + block, 1 + block))
        differences.append(_compare(before, after).within_state_contribution)

    # Reversal negates the contrast. All states in a block share the same sign.
    def score(signs):
        return abs(sum(s * d for s, d in zip(signs, differences, strict=True)))

    scores = [score(signs) for signs in product((-1, 1), repeat=6)]
    aligned = score((1, 1, 1, 1, 1, 1))
    scrambled = score((-1, 1, -1, 1, 1, -1))
    return {
        "differences": tuple(differences),
        "assignments": len(scores),
        "aligned_tail": sum(s >= aligned for s in scores),
        "scrambled_tail": sum(s >= scrambled for s in scores),
    }


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(
        "Case              dMean   dVar | population   within   centers | reweighted dVar"
    )
    for name, result in run().items():
        delta = result.reweighted_reference.variance - result.reference.variance
        print(
            f"{name:16} {result.mean_change:6.2f} {result.variance_change:6.2f} |"
            f" {result.population_contribution:10.2f} {result.within_state_contribution:8.2f}"
            f" {result.state_mean_contribution:9.2f} | {delta:15.2f}"
        )
    pairs = paired_control()
    print(
        f"Whole-pair exchanges, two-sided tails out of {pairs['assignments']}: "
        f"aligned {pairs['aligned_tail']}, scrambled {pairs['scrambled_tail']}"
    )
