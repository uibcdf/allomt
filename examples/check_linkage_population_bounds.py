"""Test how an unvisited state's admissible mass affects a linkage forecast."""

import json
from dataclasses import asdict

from check_linkage_sampling import CONTEXT, STATES

import allomt


def compare(start, end, *, joint_preference=16):
    """Vary only the population of C and keep the other two equally populated."""
    first = ((1 - start) / 2, (1 - start) / 2, start)
    last = ((1 - end) / 2, (1 - end) / 2, end)
    return allomt.assess_ensemble_linkage_sensitivity(
        CONTEXT,
        modulator="M",
        probe="P",
        population_provenance="Prescribed range for C with equal A/B shares",
        states=(
            allomt.EnsemblePopulationState(
                name,
                f"basin {name}",
                initial,
                final,
                m if name != "C" else joint_preference,
                p if name != "C" else joint_preference,
                "Fixed analytical preference",
            )
            for (name, m, p), initial, final in zip(STATES, first, last, strict=True)
        ),
    )


def run():
    return {
        "low_mass": compare(0, 1 / 128),
        "across_threshold": compare(0, 1 / 4),
        "above_threshold": compare(1 / 32, 1 / 4),
        "touching_neutrality": compare(1 / 4, 1 / 2, joint_preference=5.5),
    }


if __name__ == "__main__":
    print(
        json.dumps({name: asdict(result) for name, result in run().items()}, indent=2)
    )
