---
summary: Check whether SthK can test the remote width prediction independently of MBP.
issue: MolI/allomt#49
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_sthk.py
normative: devguide/sthk.md
blocked_by: []
supersedes: []
---

# Can the SthK reporters test a remote effect of cAMP?

## What

[AlloMT #49](https://git.uibcdf.org/MolI/allomt/issues/49) follows
[#41](https://git.uibcdf.org/MolI/allomt/issues/41) and the
[MBP probe study](../mbp_covariance.md). Check whether the SthK
reporters can test transfer to an independent receptor.

## How

Use the [coordinate panel](../validation/sthk_protocol.json) after
preliminary inspection of the structures. Keep response values masked.
Map native anchors and bound species with MolSysMT and check heavy-atom
contacts with BindingMT. Retain the direct spring rule at both cutoffs
from [the MBP comparison](../mbp_probe.md). Check each available copy
and distinguish missing coverage from direct connections.

## Why

The SthK labelling chemistry makes the experiment worth checking.
A label inside the interaction range would make a remote response
ambiguous even with perfect agreement on the measured width.

## What was refuted

A closed channel can already contain cAMP. Check occupancy explicitly.
A subunit with a missing anchor cannot establish separation.

## Scope and exclusions

Keep the full channel and C-terminal fragment distinct. Check the
adenylate kinase positions separately as a backup and reuse MBP controls.
Make no claim about the availability of a fitted width from the titles
of supplementary worksheets. Defer outcome extraction and scoring.

## Acceptance criteria

Pin the structural and literature inputs, preserve excluded cases and
add a portable replay with tests and an execution receipt. Record whether
any new pair merits a forecast under these criteria.

## Outcome

The [16-structure screen](../sthk.md) found a direct connection to
cAMP at every observed Ser361 and to Ap5A at Ala203 in adenylate
kinase. Neither reporter qualifies. Both MBP controls reproduced
their previous classifications. The [receipt](../validation/sthk_execution.json)
records the coordinate and unit checks. The [replay](../../examples/screen_sthk.py)
needs no experimental results. No forecast was issued. Independent
validation remains open under #41.
