---
summary: Assess how the reference site affects two-chain recovery in 1SUX.
issue: MolI/allomt#35
status: resolved
opened: 2026-12-14
closed: 2026-12-26
severity: medium
verification: reproduced
area: [site-recovery, resources]
guard: tests/test_site_recovery_references.py
normative: devguide/site_recovery_references.md
blocked_by: []
supersedes: []
---

# How sensitive is site recovery to the reference definition?

## Question

[AlloMT #35](https://git.uibcdf.org/MolI/allomt/issues/35) requests a
resource review for the existing `evaluate_site_recovery` operation.
The proposed control is the BTS site across the two TcTIM subunits in
1SUX. The issue identifies two candidate references, ROAD
`1SUX_B401BTS` and Q-BioLiP `BL554375`. Their reported difference is
the inclusion of A:Phe75. The original scope follows.

## First comparison to scope

1. Check the [source record from Sabueso](https://git.uibcdf.org/MolI/sabueso/src/commit/e231ccb692345e7d15353dd78cbb96bbc30480e1/devguide/pending_proposals/ligand_source_review.md)
   and the [existing study plan](../research/1tcd_study_plan.md).
   Establish access and reuse conditions before selecting inputs.
2. Fix the assembly, chain and residue correspondence and a candidate
   selection independent of either scoring reference. Keep the candidates
   fixed for both scores. The [operation](../../src/allomt/site_recovery.py)
   treats mappings supplied together as equivalent, so use a separate
   call for each definition. Retain unmapped positions and report coverage
   separately. A transfer to 1TCD requires correspondence on both chains.
3. Separate site recovery from geometric classification and evidence
   of functional modulation. Record which conclusions depend on the
   choice of reference.

## Review outcome requested

Record a use, defer or exclude decision for each resource with reasons.
Check reported versus potential sites in ASD through Sabueso, shared
ancestry and training or family overlap in ASBench and AlloBench, and
model identity, score interpretation and chain coverage for PASSer.
Identify the smallest reproducible comparison supported by the existing
API, remaining questions for Sabueso or BindingMT and when to expand
validation. The request covers no remote submission or new dependency.
[Catalog follow-up](../pending_proposals/discussions_resource_catalog.md) ·
[Component responsibilities](../COMPONENT_RESPONSIBILITIES.md)

## Outcome, 2026-12-26

The [comparison and resource decisions](../site_recovery_references.md)
answer #35 with the existing API. The [execution receipt](../validation/site_recovery_references_execution.json)
identifies the checked structures, Sabueso comparison, fixed cohort and
replay. Both reference definitions give POC-1 under deposited chain
labels and POC-5 when the two correspondences compete. Only POC-1
under the deposited mapping shares reference groups with both chains.
Removing A:Phe75 narrows the winning margin. The choice of allowed
correspondences changes which ranking recovers a match in the top three.

The [regression tests](../../tests/test_site_recovery_references.py)
distinguish that result from a two-chain hit, preserve an unresolved
chain and show on a control that dropping one residue can change the
winning candidate. The review supports a development comparison.
Independent validation still requires authorized, family-separated
inputs and a predefined endpoint. No remote prediction was requested
or run.
