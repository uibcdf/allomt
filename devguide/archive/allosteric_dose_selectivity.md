---
summary: Select tested modulator concentrations against target and comparator receptor objectives.
issue: uibcdf/allomt#10
status: resolved
opened: 2026-12-03
closed: 2026-12-03
verification: reproduced
area: [scientific-design, p05]
guard: tests/test_dose_selectivity.py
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

## Technical closeout

The source replay at `6909b65` selected the digitized BINA point at
approximately 1.1 µM under the illustrative target and comparator thresholds.
The same point became unresolved when the comparator readout was removed.
MNI-137 at 10 µM failed the comparator tolerance. The source workbook
confirmed the values at the assay ceiling for both receptor groups.
[Execution receipt](../validation/mglur2_mglur3_dose_selectivity_execution.json)

The 95 focused tests passed on the exact source. The regression guard
exercises selection, cross-activity, missing and mismatched conditions,
the shared-calibration requirement, and matching joint target evidence at
the requested concentration. The joint mGluR2 replay and the alternate
standard unit policy reproduced their respective reports byte for byte.
[Regression guard](../../tests/test_dose_selectivity.py)
