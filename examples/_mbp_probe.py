"""Generate receptor and maltose measurements without access to probe outcomes."""

import numpy as np
from _mbp_maltose import _comparison, _load, _matched
from _partner_mechanics import contacts, distances


def measure(plan, structures):
    """Repeat the MBP comparison on the new remote pair and check the excluded pair."""
    free, bound = (_load(plan, structures, code) for code in ("1OMP", "1ANF"))
    if free.sequence != bound.sequence:
        raise ValueError("incompatible MBP maps")
    ligand = bound.heavy["B"]
    direct = {n for n, _ in contacts(bound, "A", "B", plan["contacts"]["cutoff"])}
    near = distances(bound, list(bound.ca.values()), ligand).min(axis=1)
    control = plan["tmFRET"]["contact_control"]["pair"]
    window = plan["controls"]["exclude_sequence"]
    excluded = {n for n in bound.ca if any(abs(n - i) <= window for i in control)}
    (panel,) = _matched(plan, free, bound, direct | excluded)
    endpoints = panel["pairs"][0] + control
    if [bound.sequence[n] for n in endpoints] != ["GLU", "GLU", "LYS", "SER"]:
        raise ValueError("unexpected probe sites")
    pairs = np.array(panel["pairs"]) - 1
    model = plan["model"]
    return {
        "unit": model["unit"],
        "distance_unit": "angstrom",
        "contacts": sorted(direct),
        "clearances": [[n, round(float(near[n - 1]), 6)] for n in endpoints],
        "matched": panel,
        "comparisons": [
            _comparison(free, bound, pairs, model, c) for c in model["cutoffs_angstrom"]
        ],
    }
