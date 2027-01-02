---
summary: Verify second-readout value and shared assembly activity across bounded observations.
issue: MolI/allomt#99
status: active
opened: 2027-01-01
closed:
severity: medium
verification: reproduced
area: [inference, nmr, assembly]
guard: tests/test_measurement_value.py
normative:
blocked_by: []
supersedes: []
---

# Second-readout value and bounded activity

## What

R22 follows R21 with ten commissioned milestones. It tests second-readout
selection, a separate LacI construct/date panel, nuclear clustering cutoffs
and a joint fit to bounded absolute assembly observations.

## How

Keep the frozen protocols in the owning issue. Preserve the physical date
for verification and retain an independence baseline with the same marginals.
Reuse the measured nuclear matrices and compare their cuts. Constrain absolute
state activity using matched exposure records and bounded fractions.

## Why

An experiment can add expected information in a fitted model and worsen
predictions on new dates. Calibration uncertainty can also invalidate an
assembly conclusion based on an individually feasible contrast.

## What was refuted

R21 did not find an observed benefit from the second LacI readout. The
nuclear agreement at a single cutoff did not establish its stability.

## Scope and exclusions

Use bounded CPU work and pinned inputs. Preserve provider ownership and
separate eligibility, execution and scientific qualification.

## Acceptance criteria

Execute the case comparisons and document the tested scope, negative results,
mechanical guards, original references, data and remaining receiving gates.

## Executed outcome

[R22](../measurement_value.md) delivers a planning threshold, four operations
and three cases. Some policies improve held-out loss in the small new LacI
panel. The R21 replay preserves its negative same-first comparisons. PKA
nuclear co-clustering depends on cutoff, and the absolute assembly solver
distinguishes compatible, incompatible and incomplete controls. Independent
measured replication and provider receiving remain open.
