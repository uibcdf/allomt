---
summary: Retire disposable caches, build outputs and environments.
issue: uibcdf/allomt#22
status: resolved
opened: 2026-12-04
closed: 2026-12-04
severity: medium
verification: reproduced
area: [infrastructure, development]
guard:
normative: AGENTS.md
blocked_by: []
supersedes: []
---

# Closeout for temporary development resources

## What

Apply the suite's owned resource lifecycle to AlloMT build outputs, caches,
and disposable Conda and virtual environments on Ixtlilton.

## How

Check the contents, ownership and active use of explicit paths. Preserve
receipts and original artifacts needed for reproduction before removing
their scratch copies. Retire task-local environments after their last use.

## Why

Finished tests and builds can leave regenerable directories and obsolete
environments on the workspace disk. A recorded closeout keeps retained
evidence available to the next developer and makes unnecessary storage
visible.

## Scope and exclusions

The cleanup covered the AlloMT clone and explicitly identified AlloMT scratch
files. The shared `MolI_dev@3.14` profile is in active use. The PTP1B
diagnostic replay remains with [AlloMT #20](https://git.uibcdf.org/MolI/allomt/issues/20)
until exact-source replay and closeout are resumed.

## Acceptance criteria

Verify that the identified disposable paths have been removed, editable
AlloMT metadata is still available, and preserved receipts match the hashes
reported by their owning executions.

## Evidence

Removed seven generated directory trees from the AlloMT clone, representing
2,396,160 allocated bytes. Removed five scratch files representing 184,320
allocated bytes after preserving four exact reports and identifying a
superseded wheel from M4 qualification. The four preserved reports are two
BTS handoff controls and the installed M4 and Aurora A thermodynamic
replays. Their hashes matched their original run records. The shared manifest
`replays/retained-reports-2026-12-04.sha256` has SHA-256
`45e55a5088537cd90e965dd8dbd6ee4d344e637d9f884e620aadc47fe15a0e5b`.

The Conda inventory contained the active editable development profile and
showed no disposable AlloMT prefix. No task-owned environment was removed.
The local procedure now covers both a successful and a failed task closeout.
[AlloMT cleanup procedure](../shared_development_data.md#close-out-builds-caches-and-environments) ·
[Shared data receiving](shared_development_data.md)
