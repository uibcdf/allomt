---
summary: Test whether assembly redistribution accounts for an observed functional contrast.
issue: uibcdf/allomt#17
status: active
opened: 2026-12-03
closed:
verification: asserted
area: [scientific-design, p09]
guard:
normative:
blocked_by: []
supersedes: []
---

# Assembly redistribution and functional change

## What

Evaluate an assembly-only explanation for a change in an additive functional
endpoint. Retain observed function, context and any residual against the
predicted change.
[AlloMT #17](https://git.uibcdf.org/MolI/allomt/issues/17)

## How

Weight the differences in calibrated particle or subunit fractions by
supplied per-assembly activities. Compare the resulting shift with
observations that have the same target, conditions, ordered exposures
and functional normalization.

## Why

An apparent redistribution and a functional shift can be measured along
different protocols. Even when both match, a fixed-activity mixture is
one specific explanation for the functional response.

## What was refuted

The published PKM2 activity and native-MS comparisons share ligand identities.
They use different preparation conditions and exposures. Their numerical
juxtaposition cannot evaluate the calibrated mixture model.

## Scope and exclusions

Use supplied literature observations and declare the linear, fixed-activity
model explicitly. The PKM2 case retains the Table 3 functional contrast and
the Figure 4B assembly contrast. Use matched analytic controls for the
prediction and residual.
[Primary study](https://doi.org/10.7554/eLife.45068)

## Acceptance criteria

- Preserve usable observations when the two evidence channels are incompatible.
- Require complete calibrated fractions and the activities of states that
  could contribute to the shift.
- Reproduce the PKM2 context mismatch and bounded analytic outcomes.
