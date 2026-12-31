---
summary: Bound an equilibrium linkage forecast along a supplied joint population segment.
issue: MolI/allomt#86
status: resolved
opened: 2026-12-30
closed: 2026-12-30
severity: medium
verification: reproduced
area: [thermodynamics, sampling]
guard: tests/test_ensemble_linkage_sensitivity.py::test_missing_state_can_change_direction_and_peak_inside_the_interval
normative:
blocked_by: []
supersedes: []
---

# Equilibrium linkage over a population segment

## What

[AlloMT #86](https://git.uibcdf.org/MolI/allomt/issues/86) asks whether
redistribution changes the sign of coupling within a set of allowed
ligand-free populations.

## How

Receive the end population vectors with fixed relative binding factors.
Use exact quadratic comparisons to enclose the association ratio for all
mixtures of the endpoints. The [reproduction guide](../ensemble_linkage_sensitivity.md)
contains the formula, inputs and cases.

## Why

In the three-state control the ratio crosses one at a mass of 1/81 for
the previously unvisited state. A segment that includes both sides
returns an unresolved direction.

## What was refuted

The [guard](../../tests/test_ensemble_linkage_sensitivity.py) checks the
interior maximum of 49/24, above both endpoint ratios. Testing only the
endpoints can miss this maximum or miss a reversal. A result rounded
to one can also conceal a mathematically nonzero sign.

## Scope and exclusions

The study fixes the ligand preferences and supplies the population
segment. Its extrema are conditional model results. The live
[LandscapeMT population handoff](../ensemble_linkage.md#landscapemt-handoff)
remains separate.

## Acceptance criteria

Tests check the exact crossing and touching cases, internal extrema,
point agreement, validation, reciprocity and executed method credit.
The original point API retains its behavior.
