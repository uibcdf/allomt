---
summary: Select candidates against declared conformational population and kinetic goals.
issue: uibcdf/allomt#8
status: resolved
opened: 2026-12-03
closed: 2026-12-03
verification: reproduced
area: [scientific-design, p05]
guard: tests/test_conformational_selection.py
normative:
blocked_by: []
supersedes: []
---

# Candidate selection for conformational design

## What

Evaluate supplied allosteric evidence against an objective that specifies
population or kinetic changes for a declared state.
[AlloMT #8](https://git.uibcdf.org/MolI/allomt/issues/8)

## How

Apply each threshold to the entire interval of its matched contrast. Preserve
the original evidence and separate criterion decisions. Use a published
population comparison and analytic controls for combined population and
kinetic requirements. [Selection contract](../conformational_selection.md)

## Why

An allosteric design question can ask for more occupancy of one state or
different kinetics around that state. The same objective gives interpretable
criteria for candidates with specified exposures and heterogeneous evidence.

## What was refuted

In the mGluR2 replay, BINA's point estimate alone would clear the illustrative
population threshold. Its interval overlaps the threshold and leaves the
decision unresolved. MNI-137 fails through an interval entirely below the goal.

## Scope and exclusions

Select against a single declared design state and its own population and
kinetic requirements. Retain affinity and functional evidence supplied with
each candidate. Provider operations continue to supply state estimates,
binding quantities, pharmacophores and molecular design inputs.

## Acceptance criteria

- Evaluate an inclusive goal on each required contrast with explicit units.
- Preserve outcomes for missing, incompatible, overlapping or ambiguous evidence.
- Reproduce the published mGluR2 decisions, and show that a compatible candidate
  can meet combined population and kinetic goals on analytic controls.

## Technical closeout

The replay used source commit `8b433b6` and the published mouse mGluR2
occupancy summaries. Against the illustrative goal of a ten percentage point
increase in state 4 occupancy, BINA was unresolved and MNI-137 failed. The
selection was empty. An independent calculation reproduced both ranges and
decisions. The alternate standard unit policy and both prior Aurora A
replays reproduced their reports byte for byte.
[Execution receipt](../validation/mglur2_conformational_selection_execution.json)

The 65 focused tests passed. The durable guard shows that a candidate with
compatible changes can meet a combined population and dwell time objective.
It also exercises directed rate matching, inclusive bounds, and insufficient
or conflicting evidence.
[Regression guard](../../tests/test_conformational_selection.py)
