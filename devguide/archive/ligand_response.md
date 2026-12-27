---
summary: Resolve the difference between ligand and reinforcement responses along and beyond a reporter distance.
issue: MolI/allomt#52
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_ligand_response.py
normative: devguide/ligand_response.md
blocked_by: []
supersedes: []
---

# How much of the mechanical difference does one distance capture?

## What

[AlloMT #52](https://git.uibcdf.org/MolI/allomt/issues/52) follows
the [exhaustive scan](../remote_pairs.md) under
[#41](https://git.uibcdf.org/MolI/allomt/issues/41). Compare the
receptor response after ligand relaxation with the response after
reinforcing existing contacts in the same footprint.

## How

Follow the [protocol](../validation/ligand_response_protocol.json).
Compare added stiffness and complete receptor compliance. Then apply
the same balanced forces along the three remote reporters and their
30 matched controls. Resolve the difference along the measured
distance, at other positions and at other remote positions.

## Why

A small change in the variance along a line can accompany a larger
difference in directions orthogonal to that line. The total size of
the difference and its projection are separate questions.

## What was refuted

Switching reporter positions cannot achieve the earlier gain at both
cutoffs. The scan left the vector response unresolved.

## Scope and exclusions

Keep experimental outcomes masked and the six earlier decisions
fixed. Preserve the SBD2 assembly limitation. Use the existing maps,
cutoffs and controls. No fitted weights or tests of assay sensitivity.

## Acceptance criteria

Check receptor order, common rigid modes, force balance, stiffness
budgets and every projected variance against #50. Retain a portable
calculation, a reconstruction from the four structures, checks for
degenerate comparisons, tests and an execution record.

## Outcome

The [comparison](../ligand_response.md) covered 220 loads across
12 settings. The three reporter directions captured 0.019% to
0.741% of the squared displacement gap. The gap itself was 7.54%
to 10.25% of the receptor response under the same forces. The
relative gap over all loads was sensitive to terminal coverage
in SBD2. Agreement in one distance does not imply identical
responses throughout the receptor.

The [receipt](../validation/ligand_response_execution.json) records
the direct reduced calculation and an equivalent projection of
the full compliance after the first run reached its time limit.
The [guard](../../tests/test_ligand_response.py) checks the two
unit forces, projections and site partitions, ordered controls,
undefined fractions and the effect of the SBD2 span. The next
control under #41 should match the added stiffness trace.
