---
summary: Count remote pairs that could distinguish a mobile ligand from local reinforcement.
issue: MolI/allomt#51
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_remote_pairs.py
normative: devguide/remote_pairs.md
blocked_by: []
supersedes: []
---

# Is the gain limit specific to the measured positions?

## What

[AlloMT #51](https://git.uibcdf.org/MolI/allomt/issues/51) follows
[#41](https://git.uibcdf.org/MolI/allomt/issues/41) and the
[HiSiaP and SBD2 comparison](../remote_reporters.md). Estimate how
often a different remote pair could reach the same gain.

## How

Follow the [enumeration protocol](../validation/remote_pairs_protocol.json).
Use the same maps and network models. Test the smallest attainable
gain bound across the two cutoffs before matching controls. Check
the same pair across coordinate alternatives and reference spans.

## Why

A poor choice of reporter and similarity between the models have
different implications for the next experiment.

## What was refuted

The previous reporters exceeded the matched median. That alone
could not establish that observation of their widths would favour
an explicit ligand over reinforcement.

## Scope and exclusions

This search is exploratory. Keep experimental responses masked and
the six earlier decisions unchanged. Preserve the SBD2 assembly
limitation, the two cutoffs and the original decision thresholds.

## Acceptance criteria

Account for every unordered remote pair, missing terminal coverage,
coordinate sensitivity and any survivors. Retain a portable result,
a full reconstruction using the four structures, comparisons to #50,
tests and an execution receipt.

## Outcome

The [scan](../remote_pairs.md) found no pair reaching the bound
against reinforcement at 14 Å, including the 42 SBD2 pairs that
passed it at 12 Å in the primary map. Both cutoffs were required.
There were no survivors for a common observation or matched-control
test. The [receipt](../validation/remote_pairs_execution.json) identifies
the projections and verification runs. The [guard](../../tests/test_remote_pairs.py)
checks intersections on the same pair, the common spans and the
positive and negative outcomes. The broader question remains
open under #41.
