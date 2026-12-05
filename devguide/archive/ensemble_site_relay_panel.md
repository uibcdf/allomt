---
summary: Compare allosteric route decisions with a shared-relay baseline.
issue: uibcdf/allomt#25
status: resolved
opened: 2026-12-05
closed: 2026-12-05
severity: medium
verification: reproduced
area: [scientific-design, p07, p08]
guard: tests/test_ensemble_site_relay_panel.py
normative:
blocked_by: []
supersedes: []
---

# Complete allosteric routes and their shared relay

## What

Compare accessibility, accessibility with a shared relay and accessibility
with a complete route on one set of weighted receptor frames.
[AlloMT #25](https://git.uibcdf.org/MolI/allomt/issues/25)

## How

Add a direct-edge family and require that edge in every supplied complete
route. Keep the occupied Abl deposits and run explicit upstream contact and
observation controls on a copy of their recorded contacts.

## Scope and exclusions

Pair structural decisions under the same evidence. Keep analytic
modifications labeled separately from the original experimental deposits.

## Acceptance criteria

Preserve both coverage and agreement, including complete and partial input.
Demonstrate agreement between the relay and full route on the original Abl
deposits. Exercise branch redundancy, loss of the complete route and loss of
observations with the relay unchanged.

## Technical closeout

The complete routes and the common Lys486–Lys527 edge produced the same
paired decisions on the five occupied Abl deposits. The contact controls
preserved the relay and distinguished route redundancy, known upstream
failure and unobserved upstream geometry. The complete-route criterion
made two of three definite control calls and agreed with both references.
The edge criterion made three calls and agreed with two, retaining
coverage when an upstream observation was removed.

The 52 scoped tests passed. Two runs from the exact Git archive produced
identical reports. The earlier Abl and GCK/SHP2 reports reproduced their
stored bytes after the helper change. The reproduced report and its
integrity manifest are in the shared AlloMT data root.
[Panel and results](../ensemble_site_relay_panel.md) ·
[Execution receipt](../validation/ensemble_site_relay_panel_execution.json)
