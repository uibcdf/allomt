---
summary: Verify the public basin estimator handoff for incomplete population support.
issue: MolI/allomt#88
status: blocked
opened: 2026-12-30
closed:
severity: medium
verification: reproduced
area: [thermodynamics, sampling]
guard: tests/test_milestone_cases.py::test_receive_distinguishes_declared_zero_visits_and_unassigned_mass
normative:
blocked_by: [MolI/landscapemt#7]
supersedes: []
---

# LandscapeMT population support for linkage

## What

[AlloMT #88](https://git.uibcdf.org/MolI/allomt/issues/88) verifies
whether a consumer can distinguish genuinely visited basins, a
declared basin that lacks visits, and observations outside the
declared basin partition.

## How

The [three-state handoff](../milestone_validation.md#landscapemt-population-handoff)
specifies exact coordinates and structure IDs. Tests exercise the
consumer decisions from known populations. The live driver imports
the public estimator and retains its returned identity mapping.

## Why

Excluding one known basin can reverse the association forecast
while the unassigned fraction stays zero.

## What was refuted

The current local source and development prefix still cannot load
the public provider operation. The import stops at the absent
native extension from BenchLab. The provider repository had no
published Forgejo asset available at the checkpoint.

## Scope and exclusions

The existing Aurora A ADP/TPX2 cycle replay supplies an independently
defined evaluation observable. The reviewed population and
state-specific affinity inputs are insufficient for a matched
prediction of that observable.

## Acceptance criteria

Obtain a qualified provider artifact or a site build turn. Run the
three cases and compare exact basin counts, assignments, frame IDs
and unassigned mass. Keep the conditional on observed support result
when processing zero visits. Match the construct, state definitions,
ligands and assay before forecasting the reserved molecular cycle.
[LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7)
