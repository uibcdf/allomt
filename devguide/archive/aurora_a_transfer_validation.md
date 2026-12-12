---
summary: Evaluate two reserved Aurora A observations against fixed TPX2 forecasts.
issue: MolI/allomt#31
status: resolved
opened: 2026-12-12
closed: 2026-12-12
severity: medium
verification: reproduced
area: [scientific-design, p03, p07]
guard: tests/test_aurora_a_transfer_validation.py
normative:
blocked_by: []
supersedes: []
---

# Aurora A transfer to other experimental readouts

## Question

Does the additive shift rule from the [retrospective pilot](../aurora_a_tpx2_pilot.md)
improve predictions on two other published comparisons? Each comparison has
its own source shift, baseline and scale. Neither replicates the pilot reporter.

## Method

The [issue](https://git.uibcdf.org/MolI/allomt/issues/31) specifies the
decision before extracting numbers. Publish the [inputs and both forecasts](../validation/aurora_a_transfer_protocol.json)
before reading the reserved labels. In the IR panel read only the first
three rows. In the FRET panel use the legend, the left graph and the black
apo label on the right. Keep the fourth labels in a separate file.

## Scope and acceptance

Score both comparisons, retaining failures and missing results. Compare
absolute point errors against the no-TPX2 baseline. Report how rounding
could affect the decision. Preserve the prior qualitative exposure and
the different endpoints. Provide an offline replay and tests for withholding,
units, missing data and the decision boundaries.

## Outcome

The [forecast commit](https://git.uibcdf.org/MolI/allomt/commit/3de2c446d92264d227e3681b6db6aaf555d50a20)
fixed 74% and 52 Å. The reserved labels were 85% and 54 Å. Both forecasts
improve on the baseline, yet both errors exceed their limits. Rounding
could change the distance verdict alone. Retain the comparison as a
benchmark and leave confirmation with a matched reporter open.
The guard checks both forecasts without access to the observations file,
the sixteen rounding corners per row and the point decision rules.
[Interpretation and replay](../aurora_a_transfer_validation.md) ·
[Execution receipt](../validation/aurora_a_transfer_execution.json)
