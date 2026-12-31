---
summary: Compare geometric and mechanical site ranking by held-out family.
issue: MolI/allomt#91
status: resolved
opened: 2026-12-30
closed: 2026-12-31
severity: medium
verification: reproduced
area: [validation, site]
guard: tests/test_milestone_cases.py::test_family_holdout_selection_and_related_family_sensitivity
normative:
blocked_by: []
supersedes: []
---

# Compare geometric and mechanical site ranking by held-out family

The [case guide](../milestone_validation.md#transfer-across-families)
records the inputs, execution and applicable evidence of
[AlloMT #91](https://git.uibcdf.org/MolI/allomt/issues/91).

## Outcome

Across six families the geometry reference recovers two in the top three. Functional PRS and matched mechanical contrast each recover one. Selecting a mechanical method on the other families gives zero held-out recoveries. The guard also retains SHP2 as a related-family sensitivity. The comparison reuses verified structural receipts and resolves this retrospective transfer question. Prospective design performance remains open.
