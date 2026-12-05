---
summary: Compare allosteric route decisions with a shared-relay baseline.
issue: uibcdf/allomt#25
status: open
opened: 2026-12-05
closed:
severity: medium
verification: asserted
area: [scientific-design, p07, p08]
guard:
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
