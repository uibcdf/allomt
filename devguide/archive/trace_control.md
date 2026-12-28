---
summary: Test reinforcement matched to the added receptor stiffness of a relaxed ligand.
issue: MolI/allomt#53
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_trace_control.py
normative: devguide/trace_control.md
blocked_by: []
supersedes: []
---

# Does matching added stiffness make reinforcement resemble the ligand?

## What

[AlloMT #53](https://git.uibcdf.org/MolI/allomt/issues/53) follows
the [response study](../ligand_response.md) under
[#41](https://git.uibcdf.org/MolI/allomt/issues/41). Test whether a
second control matched on added stiffness changes the separation
between the two mechanical responses.

## How

Follow the [comparison protocol](../validation/trace_control_protocol.json).
Distribute the relaxed trace increment over the same footprint edges
using both receptor endpoints. Compare the two controls on identical
maps and loads. Resolve differences of response size and alignment.

## Why

Matching the original cross-spring weight adds more than twice the
relaxed increment to the receptor stiffness trace. The control strength
could affect the conclusions from the frozen reporter panels.

## What was refuted

The earlier comparison ruled out the required gain over the original
reinforcement from a single distance at both cutoffs. It left the
effect of matching the trace open.

## Scope and exclusions

Keep all earlier controls and decisions, the SBD2 assembly caveat
and both spans. Use only coordinates and the previous mechanical
records. Keep the assay outcomes masked.

## Acceptance criteria

Check the stiffness matrices, original norms and variances, ordered
pairs and projections. Retain a portable replay, reconstruction from
coordinates, tests of matched comparisons and degenerate inputs, and
a record of the executed checks.

## Outcome

The [comparison](../trace_control.md) gave a smaller gap for SBD2
319–392 and larger gaps for HiSiaP 58–134 and SBD2 369–451. Both
cutoffs and all occupied alternatives and spans agreed on the
direction at each reporter. The maximum width gain bound against
the new control was 1.01847 over reporter settings. The earlier
decisions and outcome mask stand.

The [guard](../../tests/test_trace_control.py) checks the two
endpoints per reinforced spring, response geometry, ordered controls
and distinct operator and single-load outcomes. The
[receipt](../validation/trace_control_execution.json) records the
reconstruction from the same structures and the check against #52.
The remaining question for #41 is the distribution of reinforcement
over the footprint at a fixed total trace.
