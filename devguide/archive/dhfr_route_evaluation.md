---
summary: Determine whether fixed DHFR communication nominees outperform the baselines on independent growth measurements.
issue: MolI/allomt#85
status: resolved
opened: 2026-12-30
closed: 2026-12-30
severity: medium
verification: reproduced
area: [communication, validation]
guard: tests/test_dhfr_communication_study.py::test_live_dhfr_predictions_measurements_and_credit
normative:
blocked_by: []
supersedes: []
---

# Fixed communication nominees against DL121 growth measurements

## What

[AlloMT #85](https://git.uibcdf.org/MolI/allomt/issues/85) measures the
potential gain from a weighted communication network after
[screening 1RX2](dhfr_route_screen.md).

## How

Use the [frozen measurement rules and original inputs](../dhfr_communication.md).
The library uses Asn37 where the structure has Asp37. Leave that position
unavailable throughout. This mapping correction affects none of the
fixed nominee sets.

## Why

The light–dark growth contrast is experimentally independent of the
contact graph and yields a functional proxy across many perturbations.

## What was refuted

The primary weighted-current mean of 0.0043 did not exceed the
matched unit-current baseline of 0.0044. Degree and hops lack full
coverage, so the criterion requiring comparison to all baselines
is unresolved. The six settings do not consistently favor weighting.

## Scope and exclusions

The source and receiver are based on a native DHFR template. The
experiment uses a light-regulated fusion. This test does not isolate
propagation through a particular edge or support generalization to
another protein.

## Acceptance criteria

The guard verifies the match and the comparison at the specified
primary setting, preserves missing nominees in the denominators and
asserts distinct Ackredit records for the screen and the evaluation.
