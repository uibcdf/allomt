---
summary: Receive traceable publications and evidence with Sabueso.
issue: MolI/allomt#90
status: resolved
opened: 2026-12-30
closed: 2026-12-31
severity: medium
verification: reproduced
area: [evidence, validation]
guard: tests/test_milestone_cases.py::test_sabueso_archived_http_miss_does_not_change_curated_observations
normative:
blocked_by: []
supersedes: []
---

# Receive traceable publications and evidence with Sabueso

The [case guide](../milestone_validation.md#sabueso-acquisition-and-curated-evidence)
records the inputs, execution and applicable evidence of
[AlloMT #90](https://git.uibcdf.org/MolI/allomt/issues/90).

## Outcome

The recorded provider lookup returned two exact DOI identities and one genuinely empty response. Offline replay recovered both records with zero attempts at network access. The curated observations retain assay and condition. Two opposite synthetic claims remain visible alongside the archived missing lookup. The guard checks the real provider's trace and both claims.
