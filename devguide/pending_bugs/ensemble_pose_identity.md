---
summary: Carry the original ensemble frame and scientific site through pose evaluation.
issue: MolI/allomt#28
status: active
opened: 2026-12-11
closed:
severity: medium
verification: reproduced
area: [ensemble-sites, pharmacophores]
guard:
normative:
blocked_by: []
supersedes: []
---

# Ensemble site identity in pose evidence

## Reproduction

At commit `205384f`, an ensemble-derived pharmacophore could be generated.
Pose evaluation then required a mechanical assessment. Passing a prepared
pose report separately to joint selection also raised `AttributeError`
when resolving the site.

[Reproduction and scope](https://git.uibcdf.org/MolI/allomt/issues/28)

## Diagnosis

Both failures originate in AlloMT. Generation already validated the
original frame and atoms. The receptor belongs to the chosen footprint,
while the common site ID belongs to the decision. A provider's native
pocket identifier can differ from that common ID.

## Acceptance criteria

Follow a nonzero frame through capture, generation, evaluation and joint
selection. Reject mismatched sources or frames before evaluation and keep
site and compound diagnostics, including existing mechanical coverage.
