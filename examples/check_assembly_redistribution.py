"""Challenge a bounded assembly model with independent mean activity controls."""

import argparse
import json
from dataclasses import asdict, replace
from pathlib import Path

import allomt as allo


def run():
    context = allo.AssemblyFunctionalContext(
        "illustrative dimer",
        "matched assay",
        "turnover",
        "1/s",
        "particle_fraction",
        "per particle",
    )
    rows = tuple(
        allo.AssemblyActivityBounds(
            allo.AssemblyState(str(n), (("P", n),)),
            (f, f),
            activity,
            "independent calibration control",
        )
        for n, f, activity in ((1, 0.25, (1, 3)), (2, 0.75, (5, 8)))
    )
    reference = allo.bound_assembly_activity(
        context,
        exposures=("before",),
        states=rows,
        assumptions="exact weights in two exhaustive states",
    )
    intervention = allo.bound_assembly_activity(
        context,
        exposures=("after",),
        states=tuple(replace(r, fraction_bounds=(0.5, 0.5)) for r in rows),
        assumptions=reference.assumptions,
    )
    prediction = allo.bound_assembly_activity_contrast(
        reference, intervention, assumptions="same state calibration before and after"
    )

    def read(value, bounds):
        return allo.FunctionalReadout(
            value, context.unit, "independent analytic control", bounds
        )

    observed = allo.AssemblyFunctionalContrast(
        context, ("before",), ("after",), read(5, (5, 5)), read(4, (3.9, 4.1))
    )
    observations = {
        "overlap": observed,
        "outside": replace(observed, treated=read(5, (4.9, 5.1))),
        "point_outside_interval_overlaps": replace(
            observed, treated=read(5, (4.4, 5.1))
        ),
        "different_normalization": replace(
            observed, context=replace(context, normalization="per subunit")
        ),
    }
    return {
        "model_bounds": prediction.change_bounds,
        "kind": "analytic observations",
        "cases": {
            name: asdict(
                allo.check_assembly_activity_contrast(prediction, obs, tolerance=0)
            )
            for name, obs in observations.items()
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
