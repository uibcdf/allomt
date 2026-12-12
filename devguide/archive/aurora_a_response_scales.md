---
summary: Compare TPX2 effect scales for Aurora A fractions and two catalytic readouts.
issue: MolI/allomt#32
status: resolved
opened: 2026-12-12
closed: 2026-12-12
severity: medium
verification: reproduced
area: [scientific-design, p03, p07]
guard: tests/test_aurora_a_response_scales.py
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

## Outcome

The [forecast commit](https://git.uibcdf.org/MolI/allomt/commit/b4d93b4a9bf9ab7a06fcf1da2a3cea2d40919f18)
preceded extraction of both exact rates. A constant increment gave the
smallest point error in each assay and exceeded the 1.5-fold limit in
both. The relative response fell despite a larger absolute increase.
An odds transformation left the large IR discrepancy unresolved.

In a separate post hoc calculation the apparent ATP efficiency factors
were closer than the turnover factors. The earlier forecasts and scores
reproduced unchanged. The guard independently checks the printed estimates,
intervals, alternative outcomes, missing data and the ATP decomposition.
Matched four-condition reporter and activity evidence remains open.
[Results and replay](../aurora_a_response_scales.md) ·
[Execution receipt](../validation/aurora_a_scales_execution.json)
