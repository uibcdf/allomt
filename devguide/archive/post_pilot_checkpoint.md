---
summary: Bring the restart instructions up to date after the application pilot.
issue: MolI/allomt#36
status: resolved
opened: 2026-12-26
closed: 2026-12-26
severity: medium
verification: reproduced
area: [documentation, validation]
guard:
normative: devguide/CHECKPOINT.md
blocked_by: []
supersedes: []
---

# Post-pilot checkpoint

## What

The December 5 checkpoint directed contributors to choose a first pilot.
The pilot, audit fixes and later comparisons through #34 are already in
Forgejo. The new site-recovery request #35 was only in the tracker.
[Scope](https://git.uibcdf.org/MolI/allomt/issues/36)

## How

Keep the older snapshot accessible. Give a returning contributor one
current starting point with the source, study decisions, remaining
questions, issue owners and a small offline check. Test the commands
outside the checkout and compare the output to the original records.

## Scope and acceptance

Check the open queues against Forgejo, verify navigation and record
local and hosted validation separately. Preserve historical evidence,
including negative results. Leave the choice of the next scientific
study and any provider changes to their owning issues.

## Outcome

The [current checkpoint](../CHECKPOINT.md) links the
[December 5 snapshot](https://git.uibcdf.org/MolI/allomt/src/commit/474b39fa7881d54bdcf1b893df214565247c3edc/devguide/CHECKPOINT.md)
and gives separate restart paths for the [open 1SUX review](https://git.uibcdf.org/MolI/allomt/issues/35)
and the proposed paired-replicate study. The tracker review before opening
#36 found four open issues (#1, #3, #4, #35) and no open pull requests.
The local queue now includes #35. The signed-in UI check remains with
Diego under #4. The [admission record](../ADMISSION.md#post-pilot-check-2026-12-26)
records cancelled CI and failed policy for the tested source.

At the start of the review the checkout was clean. The local and live
Forgejo `main` tips and the annotated `0.1.0` tags matched. The local
`backup/allomt-pause-2026-11-15` branch pointed to `0689a9f`, already
reachable from `main`. A fresh clone can read that snapshot with
`git show 0689a9f:devguide/CHECKPOINT.md` without the branch name.

## Local verification on December 26

Tested a Git archive of [`a2af8ce93809be37d9e2e95414d2c06001748395`](https://git.uibcdf.org/MolI/allomt/src/commit/a2af8ce93809be37d9e2e95414d2c06001748395)
on Ixtlilton, Linux x86-64, Python 3.14.10 in `MolI_dev@3.14`. AlloMT
loaded from the archived `src`. The ordinary suite passed 407 tests with
the optional 3LKF check skipped. The command was
`python -m pytest --receptor=llm`.

The same command passed **408 tests with no skips** in 236.96 seconds
when `ALLOMT_3LKF_WORKSPACE` pointed to temporary provider archives and
`PYTHONPATH` listed `src`, the ElastNetMT root and the TopoMT root in
that order. The provider revisions, existing native extension and 3LKF
input correspond to the [#34 execution record](../validation/response_transfer_panel_execution.json).
Both file hashes and the module origins were checked before the run.
OpenMP, OpenBLAS, MKL and Numba thread limits were one. This exercise
used the shared environment for other imports.

All eight JSON output hashes matched their recorded values. Each replay
ran from the archived source with temporary output paths.

| Replay | Modes | Reference |
| --- | --- | --- |
| [Aurora A pilot](../../examples/replay_aurora_a_tpx2_pilot.py) | `--withhold` and default | [#30](../validation/aurora_a_tpx2_pilot_execution.json) |
| [Infrared and FRET](../../examples/replay_aurora_a_transfer_validation.py) | Default and `--score` | [#31](../validation/aurora_a_transfer_execution.json) |
| [Catalytic response](../../examples/replay_aurora_a_response_scales.py) | Default and `--score` | [#33, after the operation changed numerical precision](../validation/response_scales_execution.json) |
| [Seven backgrounds](../../examples/replay_response_transfer_panel.py) | Default and `--score` | [#34](../validation/response_transfer_panel_execution.json) |

The [publication record](https://git.uibcdf.org/MolI/allomt/issues/36)
identifies the documentation revision and the checks run against it.
