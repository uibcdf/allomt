---
summary: Plan measurements for unresolved assembly and matched functional decisions.
issue: uibcdf/allomt#19
status: resolved
opened: 2026-12-04
closed: 2026-12-04
verification: reproduced
area: [scientific-design, p06, p09]
guard: tests/test_assembly_measurement_planning.py
normative:
blocked_by: []
supersedes: []
---

# Measurement planning for assembly decisions

## What

Identify what evidence could resolve an assembly-based candidate decision
and plan the supplied measurements under a common budget.
[AlloMT #19](https://git.uibcdf.org/MolI/allomt/issues/19)

## How

Retain the candidate, ordered reference and treated histories, original
context, threshold and reason. Attach requests for missing or insufficient
assembly and functional observations. Use the existing portfolio optimizer
and evaluate completed evidence through the native selector.

## Why

An assembly response can meet its objective while selection still requires
matched activity. An overlapping assembly interval can also leave a separate
measurement opportunity. These requirements have different effects on
shortlist eligibility.

## What was refuted

The number of covered criteria alone gives the wrong priority for the first
PKM2 measurement bundle. Measuring the one functional gap for FBP could
resolve a decision immediately.

## Scope and exclusions

Plan caller-supplied measurement bundles with illustrative costs. Reuse
the published Figure 1c replay for assembly evidence and exercise functional
outcomes with labeled analytic controls.
[PKM2 selector](../assembly_selection.md)

## Acceptance criteria

- Preserve exact exposures, original diagnosis and required observations.
- Verify portfolio priorities and conditional outcomes at multiple budgets.
- Re-evaluate analytic functional readouts with the existing selector and
  preserve the original joint and dose planning behavior.

## Technical closeout

Exact source `27a37ec` reproduced the four PKM2 requests and all three
budgeted portfolios. One bundle selects the matched FBP turnover
measurement. Two add the combined-exposure assembly comparison. A third
covers the remaining functional requirement. Independent exhaustive
enumeration reproduced these cost and coverage decisions.

Three analytic readouts reproduced the planner's pass, fail and unresolved
predictions through the native assembly selector. The 199 scoped tests
passed. The alternate-unit planning, prior PKM2 selection and BINA planning
reports all matched their original bytes.
[Execution receipt](../validation/pkm2_measurement_planning_execution.json) ·
[Regression guard](../../tests/test_assembly_measurement_planning.py)
