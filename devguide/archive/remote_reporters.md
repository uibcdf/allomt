---
summary: Test whether HiSiaP and SBD2 reporters can distinguish explicit ligand models.
issue: MolI/allomt#50
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_remote_reporters.py
normative: devguide/remote_reporters.md
blocked_by: []
supersedes: []
---

# Can the labelled pairs distinguish a mobile ligand?

## What

[AlloMT #50](https://git.uibcdf.org/MolI/allomt/issues/50) follows
[#41](https://git.uibcdf.org/MolI/allomt/issues/41) and the
[SthK screen](../sthk.md). Test all six HiSiaP and SBD2 pairs in
[Peter et al.](https://doi.org/10.1038/s41467-022-31945-6) listed
in Supplementary Table 1.

## How

Use the [protocol](../validation/remote_reporters_protocol.json).
Preliminary coordinates and assay metadata informed selection.
Keep outcome values masked. Check author positions, contacts, direct
edges, matched pairs and the simultaneous gain required by the
[MBP test](../mbp_probe.md). Require a single possible observation
across cutoffs. Check coordinate alternatives separately.

## Why

A distant reporter could still respond no more strongly than matched
pairs or give predictions too close to a simpler model to test the
specified gain. Both questions can be decided before reading a width.

## What was refuted

The spread of raw FRET efficiencies and the variation across replicate
distance estimates refer to different quantities. Neither identifies
the distribution of probe distances within a condition.

## Scope and exclusions

Retain the SBD2 assembly mismatch and missing terminal positions.
Compare isolated chains as a sensitivity study. Defer experimental
scoring, spin-label modelling and any change to the earlier thresholds.

## Acceptance criteria

Record each pair, all exclusions, control identities and decisions,
with a portable replay, original coordinate checks, unit checks,
regression tests and an execution receipt. Record whether any pair
warrants a separate assay comparison.

## Outcome

The [comparison](../remote_reporters.md) excluded three pairs by
direct edges. The other three passed the matched-control criterion.
At unit cross weight the maximum possible gain against reinforced
contacts was a factor below 1.00642 across all coordinate choices.
The stated minimum was 1.02. No observation can meet this criterion.
The [receipt](../validation/remote_reporters_execution.json) records
the source checks and sensitivities. The [tests](../../tests/test_remote_reporters.py)
guard the selection, median comparison and common observation interval.
No experimental outcome was needed. Independent testing remains
open under #41.
