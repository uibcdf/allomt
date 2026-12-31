---
summary: Measure how a state missed by sampling changes an equilibrium linkage forecast.
issue: MolI/allomt#83
status: resolved
opened: 2026-12-30
closed: 2026-12-30
severity: medium
verification: reproduced
area: [thermodynamics, sampling]
guard: tests/test_linkage_sampling.py::test_unvisited_state_can_reverse_linkage_despite_replicate_agreement
normative:
blocked_by: []
supersedes: []
---

# Linkage forecast with an unvisited state

## What

[AlloMT #83](https://git.uibcdf.org/MolI/allomt/issues/83) measures the
cost of missing a state with a strong joint preference. It compares
known equilibrium draws and four confined runs at the same two budgets.

## How

The [case guide](../linkage_sampling.md) gives the full model, the exact
multinomial enumeration and a closed-form check of the wrong-sign rate.
Run the existing linkage forecast on each observed count vector. Test
that unassigned observed mass cannot be silently discarded.

## Why

The true ratio is approximately 1.94, while every confined forecast
equals 0.64. Independent equilibrium draws give a negative-linkage
estimate about 1% of the time at 16 observations and about 10⁻⁸ at 64.

## What was refuted

Agreement within four samples whose support is incomplete can coexist
with reversal of the coupling forecast. The example's missing state is
absent even though every observed sample has a known assignment.

## Scope and exclusions

The probabilities describe a constructed example with fixed preferences
and known state support. LandscapeMT owns population and equilibrium
diagnostics. Its live estimator could not import on the local checkout.

## Acceptance criteria

The guard checks the two forecast directions, probability of missing C,
wrong-sign and neutral probabilities, and the exact population reference.
The tests check scientific credit and rejection of unassigned mass.
