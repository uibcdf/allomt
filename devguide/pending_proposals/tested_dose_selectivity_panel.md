---
summary: Validate tested-dose selectivity with frozen receptor references and a matched baseline.
issue: uibcdf/allomt#13
status: active
opened: 2026-12-03
closed:
verification: inspected
area: [scientific-design, p07]
guard:
normative:
blocked_by: []
supersedes: []
---

# Tested-dose selectivity validation

## What

Evaluate dose selectivity and target-only decisions for the same compound,
tested concentration and receptor objective.
[AlloMT #13](https://git.uibcdf.org/MolI/allomt/issues/13)

## How

Score each selected dose against its frozen reference. Retain the native
criteria, receptor compatibility and execution availability. Compute coverage
and agreement for resolved references and paired comparisons.
[Panel and replay](../dose_decision_panel.md)

## Why

A definite target response can coexist with substantial comparator effects.
Some reported comparisons support neither eligibility nor ineligibility under
the selected tolerance. Both cases matter when evaluating a design workflow.

## What was refuted

The target-only baseline would accept zolpidem at 1 and 10 µM in the reported
GABA-A preparations. The same exposures exceed both comparator tolerances.
CL 218872 at 1 µM keeps an unresolved reference because the alpha2 response
is reported without a quantitative interval.
[Primary study](https://doi.org/10.1016/j.ejphar.2010.03.015)

## Scope and exclusions

Exercise the frozen objectives on three GABA-A constructs and the independent
prior mGluR assays. The derived controls reuse measured GABA-A responses and
remain grouped with their shared provenance in the descriptive results.

## Acceptance criteria

- Check the exact objective, dose and candidate against each reference.
- Preserve incomplete assay evidence, abstention and attempted or omitted runs.
- Reproduce selective and cross-active GABA-A exposures and the unresolved
  comparison, and measure agreement and coverage against the target-only
  baseline.
