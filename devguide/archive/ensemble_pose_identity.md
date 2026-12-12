---
summary: Carry the original ensemble frame and scientific site through pose evaluation.
issue: MolI/allomt#28
status: resolved
opened: 2026-12-11
closed: 2026-12-11
severity: medium
verification: reproduced
area: [ensemble-sites, pharmacophores]
guard: tests/test_ensemble_site_selection.py::test_ensemble_poses_retain_the_frame_and_match_the_common_site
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

## Outcome

The guard exercises both consumers, distinguishes receptor frame 2 from
ligand frame 7, and checks the site and compound mismatches separately.
The native PTP1B replay retained the earlier route and site decisions.
Its BB site and pocket key `POC-17` were distinct. Four hypotheses
round-tripped with updated MolSysMT version metadata and yielded eight
pose evaluations using the two synthetic placements from the mechanical
example. These placements test the provider interface only.
[Using the site identity](../ensemble_site_selection.md)
