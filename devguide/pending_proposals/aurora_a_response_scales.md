---
summary: Compare TPX2 effect scales for Aurora A fractions and two catalytic readouts.
issue: MolI/allomt#32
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

# Does the TPX2 response transfer on a different scale?

## What and why

The [previous test](../aurora_a_transfer_validation.md) missed both
exploratory error limits. Ask whether the discrepancy depends on the scale
of the response, and whether a change in catalytic rate can be predicted
in a second preparation. [Decision record](https://git.uibcdf.org/MolI/allomt/issues/32)

## How

Publish the [forecast inputs and decisions](../validation/aurora_a_scales_protocol.json)
before reading the two reserved rates. The approximate stimulation for
the first target was visible in the text. For each study compare a
constant rate increment and a constant rate ratio with the target
without TPX2. Revisit the earlier fraction examples on the odds scale.

## Scope and acceptance

Keep each assay separate. Report failures, ties, source limitations and
sensitivity to the quoted ranges. Identify what remains unresolved in
matching state and activity. Provide an offline replay and tests for
isolation of the observations, quantities and decision boundaries.
