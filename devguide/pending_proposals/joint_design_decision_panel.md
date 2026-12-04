---
summary: Validate joint design decisions on a reference panel with an explicit baseline.
issue: uibcdf/allomt#12
status: active
opened: 2026-12-03
closed:
verification: inspected
area: [scientific-design, p07]
guard:
normative:
blocked_by: []
supersedes: []
---

# Joint design decision panel

## What

Validate candidate eligibility and abstention on frozen functional and
conformational objectives at declared exposures.
[AlloMT #12](https://git.uibcdf.org/MolI/allomt/issues/12)

## How

Score joint selection and the functional branch of the same native report
on the same candidate and objective. Retain reference provenance, evidence
availability, outcome counts by reference and paired agreement.
[Panel and replay](../decision_panel.md)

## Why

A candidate can meet its functional criterion while failing a conformational
goal. A different case may have an unresolved reference or still require
evidence to support a call. Coverage and agreement describe these outcomes
with explicit denominators.

## What was refuted

The published P2X4 condition at 1.5 µM ivermectin meets the initial
conductance and dwell goals. The stricter 80 ms dwell control fails while
the functional baseline still selects. Withholding the dwell evidence at
the initial objective makes the joint decision unresolved.
[Primary P2X4 study](https://doi.org/10.1085/jgp.200308986)

## Scope and exclusions

This first panel exercises classification of supplied evidence. It includes
published matched P2X4 study conditions, repeated control cases built from
those measurements and one prior mGluR2 compatibility case. Its counts
describe these cases and retain their study groups.

## Acceptance criteria

- Match a selection report to the frozen joint objective and exact candidate.
- Record definite outcomes, scientific abstention, unresolved references,
  unexecuted cases and execution failures with the appropriate denominators.
- Replay matched P2X4 conductance and dwell estimates and show a selection,
  a rejection and an abstention through the same public operation.
- Preserve the case evidence and reproduce the paired functional baseline.
