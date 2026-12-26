---
summary: Evaluate interface pockets with optional coverage of every reference subunit.
issue: MolI/allomt#37
status: active
opened: 2026-12-26
closed:
severity: medium
verification: inspected
area: [site-recovery, validation]
guard:
normative:
blocked_by: []
supersedes: []
---

# Recovery across an interface

## Question and scope

[AlloMT #37](https://git.uibcdf.org/MolI/allomt/issues/37) follows the
[BTS study](../site_recovery_references.md). Can we require meaningful
overlap on each subunit without changing the default Jaccard rule?
Compare mapped recall and pocket size alongside Jaccard. This is a
structural comparison. It cannot establish a change in activity.

## Procedure fixed before scoring additional structures

Use the [protocol](../validation/interface_site_protocol.json).
MolSysMT reads the pinned assembly 1 files and checks the bound
heavy-atom contacts. Keep protein Cα identities by chain, author
number and residue name. Record unresolved positions. Use a single
declared ligand instance per case and retain the declared subunit
correspondences. The two copies of CHI in 1C50 represent symmetry
alternatives. Never take their union. GluN2A and GluN1 have distinct
roles and cannot be exchanged.

Run native TopoMT fpocket4 on both protein chains of frame 0 of the
structure without the modulator. Compare all pockets on the same
descending geometry ranking, with equal scores sharing a rank.
Fix top three, positive Jaccard and at least 50% reference mapping.
In the optional comparison apply the same coverage floor to every
subunit, require a mapped residue on each and restrict the maximum
to candidates hitting every side of a single qualifying mapping.
Keep rejected overlaps visible. Record all ties and the highest
mapped recall independently of the best Jaccard. Measure pocket
size in distinct receptor groups. Retain absent mappings, detector
misses, unranked candidates and failures in the study record.

## Cases and interpretation

The new structural cases are muscle glycogen phosphorylase B and
the human NMDA receptor ligand-binding domain heterodimer. Their
contacts and chain correspondence were inspected before running
the detector. The 2GPN input avoids the additional solvent and
modified cysteine in the alternative 7P7D. Both map all CHI contacts.
Use GluA2 as a previous homodimer control in the same broad receptor
family as the NMDA domains. Keep both previous TcTIM definitions
as development controls. Count each new family once. This small
comparison uses no trained classifier or external prediction service.

## Acceptance

Protect the original API and serialized results. Exercise mapping
gaps, mixed subunits, alternative mappings, ties, thresholds and
failed cases. Test panel compatibility. Provide an offline replay
and a structural verification route with input identities and results.
