---
summary: State-dependent pocket selection with same-frame route support.
issue: uibcdf/allomt#20
status: open
opened: 2026-12-04
closed:
severity: medium
verification: asserted
area: [core]
guard:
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
