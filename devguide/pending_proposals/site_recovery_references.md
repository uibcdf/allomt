---
summary: Assess how the reference site affects two-chain recovery in 1SUX.
issue: MolI/allomt#35
status: open
opened: 2026-12-14
closed:
severity: medium
verification: inspected
area: [site-recovery, resources]
guard:
normative:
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
the inclusion of A:Phe75. This record captures the request. Reference
verification and scoring remain open.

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
[Catalog follow-up](discussions_resource_catalog.md) ·
[Component responsibilities](../COMPONENT_RESPONSIBILITIES.md)
