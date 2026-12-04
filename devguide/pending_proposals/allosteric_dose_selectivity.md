---
summary: Select tested modulator concentrations against target and comparator receptor objectives.
issue: uibcdf/allomt#10
status: active
opened: 2026-12-03
closed:
verification: inspected
area: [scientific-design, p05]
guard:
normative:
blocked_by: []
supersedes: []
---

# Allosteric selectivity at tested concentrations

## What

Find the modulator concentrations where each candidate satisfies the required
target and comparator receptor criteria.
[AlloMT #10](https://git.uibcdf.org/MolI/allomt/issues/10)

## How

Evaluate each declared point using measured assay profiles. Apply any required
conformational criterion on the target at the same concentration. Carry the
reports and decision reasons for each assay.
[Dose selectivity contract](../dose_selectivity.md)

## Why

For a design question, activity can qualify at one concentration and fail
or lack evidence at another. A candidate needs a supported dose that meets
all of the declared receptor requirements.

## What was refuted

The BINA figure declares receptor-specific glutamate EC20 conditions. Its
normalized responses support independent thresholds under those conditions.
The reported MNI-137 calcium inhibition is at the assay ceiling in both
receptor groups and fails the comparator tolerance.

## Scope and exclusions

Evaluate discrete tested concentrations and retain the measured assay
readouts. Quantitative differences of modulation use an explicitly common
calibration. The reported effects serve as design evidence on their stated
scales and uncertainty.

## Acceptance criteria

- Attribute every comparison to the exact compound and tested concentration.
- Require the target and comparator conditions at every tested concentration,
  with a joint functional and conformational target requirement when declared.
- Validate selectivity, cross-activity and missing evidence using analytic
  controls and reproducible observations from the two published assay cases.
