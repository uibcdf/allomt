"""Receive three-state population support before applying AlloMT linkage."""

import json
from dataclasses import asdict
from math import isclose

from check_linkage_population_bounds import compare
from check_linkage_sampling import forecast

BASINS = {"A": (-1.5, -0.5), "B": (-0.5, 0.5), "C": (0.5, 1.5)}


def receive(populations, counts, unassigned_fraction):
    """Keep unvisited declared basins and unassigned observations distinct."""
    if tuple(populations) != tuple(BASINS) or tuple(counts) != tuple(BASINS):
        raise ValueError("unexpected basin axis")
    if not all(0 <= p <= 1 for p in (*populations.values(), unassigned_fraction)):
        raise ValueError("invalid established mass")
    if not isclose(sum(populations.values()) + unassigned_fraction, 1, abs_tol=1e-12):
        raise ValueError("basin and unassigned mass must sum to one")
    missing = [name for name, count in counts.items() if count == 0]
    output = {
        "populations": dict(populations),
        "counts": dict(counts),
        "unvisited": missing,
        "unassigned_fraction": unassigned_fraction,
    }
    if unassigned_fraction > 0:
        return {**output, "status": "unassigned_mass", "point": None}
    result = forecast(tuple(populations.values()))
    if not missing:
        return {
            **output,
            "status": "all_declared_basins_visited",
            "point": result.association_ratio,
        }
    output.update(
        status="conditional_on_observed_support", point=result.association_ratio
    )
    if missing == ["C"] and populations["A"] == populations["B"] == 0.5:
        # An externally declared analytical sensitivity range for this control.
        # Zero visits alone does not constrain the upper bound of C.
        output["declared_sensitivity"] = asdict(compare(0, 0.25))
    return output


def run():
    import numpy as np
    from landscapemt.equilibrium import basin_populations

    cases = {
        "complete": (-1, -1, -1, 0, 0, 0, 1, 1),
        "unvisited": (-1, -1, -1, -1, 0, 0, 0, 0),
        "unassigned": (-1, -1, -1, 0, 0, 0, 1, 2),
    }
    output = {}
    first = 11
    for name, frames in cases.items():
        ids = np.arange(first, first + 2 * len(frames), 2)
        result = basin_populations(
            np.asarray(frames, dtype=float),
            BASINS,
            kT=1.0,
            source_indices=ids,
            uncertainty=None,
        )
        received = receive(
            result.populations, result.counts, result.unassigned_fraction
        )
        received["assignments"] = [int(i) for i in result.assignments]
        received["source_indices"] = {
            name: indices.tolist() for name, indices in result.source_indices.items()
        }
        received["unassigned_ids"] = [int(i) for i in ids[result.assignments < 0]]
        received["provider_metadata"] = {
            k: result.metadata.get(k)
            for k in ("n_samples", "n_trajectories", "uncertainty_method")
        }
        output[name] = received
    return output


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
