---
summary: State-dependent pocket selection with same-frame route support.
issue: uibcdf/allomt#20
status: resolved
opened: 2026-12-04
closed: 2026-12-04
severity: medium
verification: reproduced
area: [scientific-design, p01, p08]
guard: tests/test_ensemble_site_selection.py
normative:
blocked_by: []
supersedes: []
---

# State-dependent pocket selection with same-frame route support

## What

Compare state-dependent pocket observations across declared receptor frame
cohorts for P01 and P08. Require co-occurrence of a pocket and route when the
design objective calls for joint support.

## How

Compare the same pocket observations using accessibility and then using both
accessibility and route support. Carry uncertainty from incomplete frames.
Keep the selection linked to its source frame and original atoms.

## Why

A geometrically accessible pocket and a route observed elsewhere in the
ensemble can yield high separate support without coexisting.

## Scope and exclusions

AlloMT interprets supplied access observations and fixed geometrical routes.
TopoMT supplies the pocket observations and PharmacophoreMT supplies receptor
features and pharmacophores.

## Acceptance criteria

Replay a published structural contrast and include incomplete observations.
Verify native PharmacophoreMT feature and hypothesis provenance on a selected
observation.

## Technical closeout

The PTP1B replay used the structure files in the AlloMT shared data
area. In the observed conditions, both objectives selected BB3. Removing
the BB3 route observation preserved the accessibility decision and
left the joint decision unresolved, with bounds `[0, 1]`. The analytic
tests distinguish pockets that are equally accessible but have their
route support in different frames.

The BB3 handoff retained all 46 selected receptor atoms, frame zero and
the declared chemical state. PharmacophoreMT identified two aromatic
features and generated four native hypotheses whose exported participant
metadata matched the source features. The archived report and four native
models reproduced byte-for-byte on a second run from the same source
archive. The 72 scoped tests passed. Earlier diagnostic outputs were
superseded by the hash-verified shared replay.

The case uses a ligand-mapped footprint and three deposited structures,
with paths chosen from one of the bound structures. It assesses
coexistence of pocket accessibility and route geometry within the
declared conditions.
[AlloMT #20](https://git.uibcdf.org/MolI/allomt/issues/20) ·
[Workflow](../ensemble_site_selection.md) ·
[Execution receipt](../validation/ptp1b_ensemble_site_selection_execution.json)
