"""Exercise a shared absolute-activity fit with bounded assembly fractions."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import allomt as allo


def observations():
    context = allo.AssemblyFunctionalContext(
        "analytic assembly",
        "matched",
        "turnover",
        "1/s",
        "particle_fraction",
        "per particle",
    )
    monomer = allo.AssemblyState("monomer", (("P", 1),))
    dimer = allo.AssemblyState("dimer", (("P", 2),))

    def arm(label, first, second, activity):
        composition = allo.bound_assembly_activity(
            context,
            exposures=(label,),
            assumptions="two exhaustive states and shared activity bounds",
            states=tuple(
                allo.AssemblyActivityBounds(
                    state, fraction, (0, 10), "analytic calibration"
                )
                for state, fraction in ((monomer, first), (dimer, second))
            ),
        )
        readout = (
            None
            if activity is None
            else allo.FunctionalReadout(
                sum(activity) / 2, "1/s", "declared observed enclosure", activity
            )
        )
        return allo.AssemblyActivityObservation(composition, readout)

    return {
        "bounded_compatible": (
            arm("reference", (0.45, 0.55), (0.45, 0.55), (4.4, 5.6)),
            arm("increase", (0.20, 0.30), (0.70, 0.80), (5.75, 6.25)),
            arm("decrease", (0.70, 0.80), (0.20, 0.30), (3.75, 4.25)),
        ),
        "same_composition_contradiction": (
            arm("reference", (0.5, 0.5), (0.5, 0.5), (4.9, 5.1)),
            arm("intervention", (0.5, 0.5), (0.5, 0.5), (5.9, 6.1)),
        ),
        "normalization_restricts_fraction": (
            arm("reference", (0.5, 0.5), (0.1, 0.9), (4.9, 5.1)),
            arm("intervention", (0.5, 0.5), (0.1, 0.9), (5.9, 6.1)),
        ),
        "missing_absolute_observation": (
            arm("reference", (0.45, 0.55), (0.45, 0.55), (4.9, 5.1)),
            arm("intervention", (0.20, 0.30), (0.70, 0.80), None),
        ),
    }


def run():
    return {
        name: asdict(allo.fit_bounded_two_state_activities(rows))
        for name, rows in observations().items()
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
