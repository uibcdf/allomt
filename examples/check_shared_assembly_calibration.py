"""Show how individually compatible assembly contrasts can disagree jointly."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import allomt as allo


def run():
    context = allo.AssemblyFunctionalContext(
        "analytical target",
        "same preparation",
        "turnover",
        "1/s",
        "particle_fraction",
        "per particle",
    )

    def assembly(label, fraction):
        return allo.bound_assembly_activity(
            context,
            exposures=(label,),
            states=tuple(
                allo.AssemblyActivityBounds(
                    allo.AssemblyState(str(n), (("P", n),)),
                    (p, p),
                    (0, 10),
                    "declared calibration",
                )
                for n, p in ((1, 1 - fraction), (2, fraction))
            ),
            assumptions="exact fractions over two exhaustive states",
        )

    def read(value, width=0):
        return allo.FunctionalReadout(
            value,
            "1/s",
            "constructed independent activity",
            (value - width, value + width),
        )

    reference = assembly("reference", 0.5)
    reference_observation = read(5)

    def contrast(label, fraction, value, width=0):
        treated = assembly(label, fraction)
        prediction = allo.bound_assembly_activity_contrast(
            reference, treated, assumptions="invariant per-state activity"
        )
        observation = allo.AssemblyFunctionalContrast(
            context,
            reference.exposures,
            treated.exposures,
            reference_observation,
            read(value, width),
        )
        return allo.check_assembly_activity_contrast(
            prediction, observation, tolerance=0
        )

    first = contrast("A", 0.75, 6)
    results = {
        "shared_difference": (first, contrast("B", 0.25, 4, 0.125)),
        "inconsistent_differences": (first, contrast("B", 0.25, 4.5, 0.125)),
        "no_redistribution_contradiction": (first, contrast("B", 0.5, 5.5, 0.125)),
    }
    return {
        key: asdict(allo.check_shared_two_state_calibration(rows))
        for key, rows in results.items()
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
