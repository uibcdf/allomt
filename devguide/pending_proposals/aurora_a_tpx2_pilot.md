---
summary: Test transfer of the TPX2 population shift across Aurora A phosphorylation states.
issue: MolI/allomt#30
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

# Aurora A and TPX2

## Question

Does carrying the unphosphorylated TPX2 shift over to phosphorylated
Aurora A explain the reported active-loop fraction better than keeping
the phosphorylated apo value? This exploratory case follows
[the pilot discussion](https://git.uibcdf.org/MolI/allomt/issues/3).
[Scope and decision rules](https://git.uibcdf.org/MolI/allomt/issues/30)

## Method and decision

Use the published K224C/S283C fits. Exclude the phosphorylated TPX2
observation from both predictions, then evaluate the residuals. A
residual range excluding zero challenges that prediction under the
stated sensitivity assumptions. A range spanning zero leaves the
discrepancy unresolved. Check the inactive-loop fit separately.

## Scope and acceptance

Replay the existing population example. Preserve units, provenance and
the original fits. Withholding the fourth condition must leave both
predictions intact and remove both verdicts. Report the limits of a
retrospective comparison on one reporter and one TPX2 concentration.
No new public operation or experimental work is required.
