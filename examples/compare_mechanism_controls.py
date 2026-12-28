"""Compare five exact controls. The equilibrium model predicts only B and linkage."""

import argparse
from dataclasses import dataclass
from math import isclose
from statistics import mean, pvariance

from allomt import (
    BindingCycleContext,
    EnsembleBindingState,
    StateKineticContext,
    StateKineticEstimate,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    compare_state_kinetics,
    compare_state_populations,
    predict_ensemble_linkage,
)

CONTEXT = BindingCycleContext(
    "synthetic two-state receptor",
    "fixed buffer",
    ThermodynamicQuantity(300, "K"),
    "1 mol/L",
)
A = StatePopulationContext(
    CONTEXT.target, "A", "x < 0", CONTEXT.conditions, temperature=CONTEXT.temperature
)
B = StatePopulationContext(
    CONTEXT.target, "B", "x >= 0", CONTEXT.conditions, temperature=CONTEXT.temperature
)


@dataclass(frozen=True)
class Observations:
    """Analytical responses, a two-point distribution and directed rates in 1/s."""

    remote: float = 0
    fluctuations: tuple[float, float] = (-1, 1)
    forward: float = 1
    reverse: float = 3

    @property
    def stationary_b(self):
        return self.forward / (self.forward + self.reverse)


REFERENCE = Observations()
# A unit spring between two unit tethers gives 2x - y = 1 and 2y - x = 0.
OBSERVED = {
    "M": Observations(remote=1 / 3),
    "P": Observations(forward=3, reverse=1),
    "F": Observations(fluctuations=(-2, 2)),
    "K": Observations(forward=4, reverse=12),
    "N": Observations(),
}
# Independent model inputs. No treated rate, variance or displacement enters.
MODULATOR_FACTORS = {"M": (1, 1), "P": (1, 9), "F": (1, 1), "K": (1, 1), "N": (1, 1)}


def forecast(populations, modulator_factors, probe_factors=(1, 3)):
    return predict_ensemble_linkage(
        CONTEXT,
        probe="probe",
        modulator="modulator",
        states=[
            EnsembleBindingState(
                s.state, s.state_definition, p, m, r, "analytical control"
            )
            for s, p, m, r in zip(
                (A, B), populations, modulator_factors, probe_factors, strict=True
            )
        ],
    )


def _exact(value, unit):
    return ThermodynamicQuantity(value, unit, (value, value))


def _rate_change(origin, destination, before, after):
    transition = StateKineticContext(
        origin, "transition_rate", "two-state jump", destination
    )
    return compare_state_kinetics(
        transition,
        modulator="modulator",
        observations=[
            StateKineticEstimate(
                transition, ligand, _exact(rate, "1/s"), "analytical rate"
            )
            for ligand, rate in ((None, before), ("modulator", after))
        ],
    ).change.value


def _observed_changes(after):
    before = REFERENCE
    shift = compare_state_populations(
        B,
        modulator="modulator",
        observations=[
            StatePopulation(
                B,
                ligand,
                _exact(row.stationary_b, "dimensionless"),
                "stationary fraction",
            )
            for ligand, row in ((None, before), ("modulator", after))
        ],
    )
    forward = _rate_change(A, B, before.forward, after.forward)
    reverse = _rate_change(B, A, before.reverse, after.reverse)
    return {
        "remote": after.remote - before.remote,
        "population_b": shift.change.value,
        "mean": mean(after.fluctuations) - mean(before.fluctuations),
        "variance": pvariance(after.fluctuations) - pvariance(before.fluctuations),
        "forward_per_s": forward,
        "reverse_per_s": reverse,
        "relaxation_per_s": forward + reverse,
    }


def run():
    """Return the predicted equilibrium endpoints and separate observed contrasts."""
    rows = {}
    for name, factors in MODULATOR_FACTORS.items():
        model = forecast((0.75, 0.25), factors)
        state = model.states[1]
        rows[name] = {
            "predicted_change_b": state.modulator_only - state.reference.population,
            "association_ratio": model.association_ratio,
            "observed_changes": _observed_changes(OBSERVED[name]),
        }
    return rows


def _complete_fractions(result):
    if result.unassigned_fraction != 0:
        raise ValueError("unassigned mass prevents a complete forecast")
    return result.populations["A"], result.populations["B"]


def check_landscapemt():
    """Optional live comparison with a built LandscapeMT. No fallback estimator."""
    import numpy as np
    from landscapemt.equilibrium import basin_populations

    def estimate(last, weights=None):
        return basin_populations(
            np.array([-1.0, -1.0, -1.0, last]),
            {"A": (-2.0, 0.0), "B": (0.0, 2.0)},
            kT=1.0,
            weights=weights,
            weight_source="analytical occupancy" if weights is not None else None,
            source_indices=np.array([5, 7, 11, 17]),
            uncertainty=None,
        )

    baseline = estimate(1.0)
    weighted = estimate(1.0, np.array([1.0, 1.0, 1.0, 9.0]))
    for result in (baseline, weighted):
        np.testing.assert_array_equal(result.assignments, [0, 0, 0, 1])
        np.testing.assert_array_equal(
            result.source_indices["A"], [[0, 5], [0, 7], [0, 11]]
        )
        np.testing.assert_array_equal(result.source_indices["B"], [[0, 17]])
    reference = _complete_fractions(baseline)
    np.testing.assert_allclose(reference, [0.75, 0.25], rtol=0, atol=1e-12)
    prediction = forecast(reference, MODULATOR_FACTORS["P"])
    np.testing.assert_allclose(
        _complete_fractions(weighted),
        [s.modulator_only for s in prediction.states],
        rtol=0,
        atol=1e-12,
    )
    if not isclose(estimate(3.0).unassigned_fraction, 0.25):
        raise ValueError("unexpected unassigned mass")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--landscapemt",
        action="store_true",
        help="Also check the public basin estimator",
    )
    args = parser.parse_args()
    if args.landscapemt:
        check_landscapemt()
        print("LandscapeMT weighted and unassigned controls passed")
    print(
        "Case   predicted dB   alpha | observed dB   remote   mean   variance   relaxation (1/s)"
    )
    for case, row in run().items():
        changes = row["observed_changes"]
        print(
            f"{case:4} {row['predicted_change_b']:14.3f} {row['association_ratio']:7.3f} |"
            f"{changes['population_b']:12.3f} {changes['remote']:8.3f} {changes['mean']:6.3f}"
            f"{changes['variance']:10.3f} {changes['relaxation_per_s']:14.3f}"
        )
