"""Separate two-state occupancy and relaxation changes using supplied rates."""

import argparse
import json
from hashlib import sha256
from math import log
from pathlib import Path

import compare_mechanism_controls as controls

from allomt import (
    StateKineticContext,
    StateKineticEstimate,
    StatePopulationContext,
    ThermodynamicQuantity,
    compare_state_kinetics,
    compare_two_state_exchange,
)

# At this delay half of a displacement from reference equilibrium remains.
DELAY = ThermodynamicQuantity(log(2) / 4, "s")


def _rates(origin, destination, before, after):
    context = StateKineticContext(
        origin, "transition_rate", "two-state jump", destination
    )
    return compare_state_kinetics(
        context,
        modulator="M",
        observations=[
            StateKineticEstimate(
                context,
                ligand,
                ThermodynamicQuantity(rate, "1/s", (rate, rate)),
                "analytical rate",
            )
            for ligand, rate in ((None, before), ("M", after))
            if rate is not None
        ],
    )


def run():
    """Use the five controls and two extra cases with mixed and missing effects."""
    before = controls.REFERENCE
    cases = {
        name: (row.forward, row.reverse) for name, row in controls.OBSERVED.items()
    }
    cases.update(mixed=(6, 2), incomplete=(4, None))
    return {
        name: compare_two_state_exchange(
            _rates(controls.A, controls.B, before.forward, forward),
            _rates(controls.B, controls.A, before.reverse, reverse),
        )
        for name, (forward, reverse) in cases.items()
    }


def aurora_a():
    """Reuse the published rate estimates and their dependence on population data."""
    root = Path(__file__).resolve().parents[1] / "devguide" / "validation"
    content = (root / "aurora_a_kinetic_execution.json").read_bytes()
    if (
        sha256(content).hexdigest()
        != "b1184fe31d23149933a53513695431aa65a58f47956c2c540ae0de6d3c898101"
    ):
        raise ValueError("unexpected Aurora A kinetic receipt")
    receipt = json.loads(content)
    content = (root / "aurora_a_kinetic_protocol.json").read_bytes()
    if sha256(content).hexdigest() != receipt["protocol_sha256"]:
        raise ValueError("Aurora A state definitions do not match the receipt")
    protocol = json.loads(content)
    states = {
        state: StatePopulationContext(
            protocol["target"], state, definition, protocol["conditions"]
        )
        for state, definition in protocol["states"].items()
    }
    modulator = protocol["modulator"]

    def rates(name):
        row = receipt["kinetics"][name]
        context = StateKineticContext(
            states[row["origin"]],
            row["endpoint"],
            row["definition"],
            states[row["destination"]],
        )
        return compare_state_kinetics(
            context,
            modulator=modulator,
            observations=[
                StateKineticEstimate(
                    context,
                    ligand,
                    ThermodynamicQuantity(**row[arm]["estimate"]),
                    row[arm]["provenance"],
                    row[arm]["derivation"],
                )
                for arm, ligand in (("reference", None), ("treated", modulator))
            ],
        )

    comparison = compare_two_state_exchange(
        rates("enter active loop"), rates("leave active loop")
    )
    return comparison, receipt["population"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--aurora", action="store_true", help="Also check the recorded Aurora A example"
    )
    args = parser.parse_args()
    print(f"Common preparation in A, delay {DELAY.value:.6f} s")
    print("Case          Stationary dB    dTime (s)    dB at delay    Pattern")
    for name, result in run().items():
        transient = result.compare_at_time(initial_population=0, delay=DELAY)
        changes = (
            result.population.change,
            result.relaxation_time_change,
            transient.change,
        )
        fields = [
            f"{x.value:13.6f}" if x is not None else f"{'missing':>13}" for x in changes
        ]
        print(f"{name:13} {' '.join(fields)}    {result.pattern}")
    if args.aurora:
        result, population = aurora_a()
        print("Aurora A consistency check. Exit rates depend on population estimates.")
        for name in ("reference", "treated"):
            arm = getattr(result, name)
            observed = population[name]["estimate"]["value"]
            print(
                f"{name}: implied B {arm.stationary.estimate.value:.6f}, reported B {observed:.2f}, "
                f"relaxation {arm.relaxation_time.value:.6f} s"
            )
