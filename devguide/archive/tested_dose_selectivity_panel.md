---
summary: Validate tested-dose selectivity with frozen receptor references and a matched baseline.
issue: uibcdf/allomt#13
status: resolved
opened: 2026-12-03
closed: 2026-12-03
verification: reproduced
area: [scientific-design, p07]
guard: tests/test_dose_decision_panel.py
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

## Technical closeout

The exact source `c16607d` reproduced all 13 labeled cases. Verification
against the archived article checked all 27 Table 1 entries, including two
non-significant annotations without numerical estimates. The full selector
agreed on 10 of 10 paired calls, and the target-only baseline agreed on three.
Withholding the α2 reading at the eligible zolpidem exposure left the full
decision unresolved.
[Execution receipt](../validation/dose_selectivity_panel_execution.json)

All 114 focused tests passed. The guard verifies exact compound and dose
correspondence, context mismatch, reference and agreement denominators, and
retention of the target conformational requirement in the baseline.
The alternate-unit report and both prior replays matched their reports byte
for byte.
[Regression guard](../../tests/test_dose_decision_panel.py)
