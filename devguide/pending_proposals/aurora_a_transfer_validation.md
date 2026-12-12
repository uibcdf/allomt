---
summary: Evaluate two reserved Aurora A observations against fixed TPX2 forecasts.
issue: MolI/allomt#31
status: active
opened: 2026-12-12
closed:
severity: medium
verification: inspected
area: [scientific-design, p03, p07]
guard:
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
