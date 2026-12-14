---
summary: Compare probe responses across scales with explicit assay matching and uncertainty.
issue: MolI/allomt#33
status: resolved
opened: 2026-12-14
closed: 2026-12-14
severity: medium
verification: reproduced
area: [functional, scientific-design]
guard: tests/test_response_scales.py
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

## Outcome

The [public operation](../response_scales.md) returns an evidence match,
the existing additive contrast and separate predictions with uncertainty.
The caller declares the endpoint kind, calibrated assay and scientific
tolerance. The Aurora A example retains the responsibility for ranking
point errors and for the post hoc ATP check.

An early calculation rounded the prediction before scoring. When the
prediction is one third and the observation one half, this could reject
an exact 1.5-fold limit. The guard checks that case and the adjacent
lower tolerance. The operation now carries the rational prediction
through error calculation. The rate scores, point decisions and ATP
calculation remain unchanged. The [receipt](../validation/response_scales_execution.json)
records the last-digit differences in four retrospective odds errors.

The boundary accepts the existing typed records and a fixed-unit
tolerance. It performs no alias processing, unit conversion, backend
loading, diagnostic emission or external service calls. The installed
checks use a non-default PyUnitWizard policy. Revisit the common provider
contracts if those boundaries expand.
