---
summary: Compare probe responses across scales with explicit assay matching and uncertainty.
issue: MolI/allomt#33
status: active
opened: 2026-12-14
closed:
severity: medium
verification: inspected
area: [functional, scientific-design]
guard:
normative:
blocked_by: []
supersedes: []
---

# Transfer a probe effect between preparations

## Question

Can a change in a probe response be carried from one preparation to
another on a specified scale? The [Aurora A study](../aurora_a_response_scales.md)
implemented the arithmetic in an example and chose its own point rule.
Other studies need an explicit context check and a decision based on
the entire supplied range. [Scope](https://git.uibcdf.org/MolI/allomt/issues/33)

## Method and scope

Reuse AlloMT's assay, readout, modulation, quantity and evidence records.
Compare the target control with predictions from an increment, a factor
for positive measurements or an odds ratio for fractions. Keep eligibility
of the two preparations separate from each prediction's agreement with
the observation. Leave scientific thresholds and calibration to callers.

## Acceptance

Test missing conditions, context mismatches, exact limits, domains and
uncertainty. Reproduce the existing Aurora A reports and exercise an
independent example through an installed package. Preserve historical
inputs and decisions.
