"""Regenerate the remote-pair inputs using the coordinate models from #50."""

from itertools import combinations

import numpy as np
from _partner_mechanics import compare
from _remote_reporters import _clearance, _crop, _load, _project


def _projections(net, pairs, size, model):
    # Limit the pair-by-mode arrays while reusing the same eigensystem.
    return np.concatenate(
        [
            _project(net, pairs[i : i + 1024], size, model)
            for i in range(0, len(pairs), 1024)
        ]
    )


def _check_panel(reference, axis, item, alt, values):
    """Compare earlier reporters *and every control* on their original axes."""
    keys = {tuple(pair): i for i, pair in enumerate(axis.tolist())}
    positions = [
        keys[tuple(sorted(pair))]
        for panel in reference["panels"]
        for pair in panel["pairs"]
    ]
    original = item["bound"][alt]
    mobile = next(entry["values"] for entry in original["C"] if entry["weight"] == 1)
    for role, expected in (("B", original["B"]), ("I", original["I"]), ("C", mobile)):
        np.testing.assert_allclose(values[role][positions], expected, rtol=0, atol=1e-8)


def _networks(plan, spec, reference, structures):
    """Yield one occupied map at a time, on a common axis for both cutoffs."""
    bound = {
        alt: _load(plan, spec, spec["bound"], spec["chain"], alt, structures)
        for alt in plan["locations"]
    }
    geometry = {alt: _clearance(plan, spec, s) for alt, s in bound.items()}
    if geometry != reference["geometry"]:
        raise ValueError("reporter geometry differs from #50")
    excluded = {n for g in geometry.values() for n in g["contacts"] + g["springs"]}
    model = plan["model"]
    first = spec["first"]
    # The unoccupied variances cancel, but each proposed anchor must
    # still be present with the same identity in its reference chain.
    for chain in dict.fromkeys(chain for chain, _ in spec["references"]):
        end = max(last for ref, last in spec["references"] if chain == ref)
        for alt in plan["locations"]:
            free = _load(plan, spec, spec["free"], chain, alt, structures)
            sequence = _crop(free, first, end).sequence
            if any(_crop(s, first, end).sequence != sequence for s in bound.values()):
                raise ValueError("mismatched unoccupied receptor map")
    for last in dict.fromkeys(n for _, n in spec["references"]):
        sites = sorted(set(range(first, last + 1)) - excluded)
        axis = np.array(list(combinations(sites, 2)))
        pairs = axis - first
        for alt, source in bound.items():
            s = _crop(source, first, last)
            comparisons = {}
            for item in reference["comparisons"]:
                if item["last"] != last:
                    continue
                cutoff = item["cutoff"]
                out = compare(
                    s, s.heavy["B"], pairs, cutoff, model, _projections, weights=[1]
                )
                footprint = out["footprint"]
                if footprint != item["bound"][alt]["footprint"] or set(
                    sites
                ).intersection(footprint):
                    raise ValueError("inconsistent direct spring map")
                values = {"B": out["B"], "I": out["I"], "C": out["C"][0]["values"]}
                _check_panel(reference, axis, item, alt, values)
                if any(
                    not np.all(
                        np.isfinite(v)
                        & (v > 0)
                        & (v <= values["B"] + model["tolerance"])
                    )
                    for v in values.values()
                ):
                    raise ValueError("unexpected distance variance")
                comparisons[cutoff] = values
            yield last, alt, axis, comparisons


def measure(plan, previous, structures):
    """Emit predictions in map, author pair and cutoff order."""
    for name, spec in plan["systems"].items():
        for last, alt, axis, values in _networks(
            plan, spec, previous["systems"][name], structures
        ):
            for index, (i, j) in enumerate(axis.tolist()):
                for cutoff, row in values.items():
                    # Store the #50 tolerance (1e-8) consistently across
                    # application unit policies after checking the raw values.
                    yield (
                        name,
                        last,
                        alt,
                        i,
                        j,
                        cutoff,
                        "angstrom",
                        "dimensionless",
                        *(round(float(row[key][index]), 8) for key in ("B", "I", "C")),
                    )
