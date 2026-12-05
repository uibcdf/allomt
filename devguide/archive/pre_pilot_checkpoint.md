---
summary: Document the implemented library and reproducible cases before the pilot pause.
issue: uibcdf/allomt#26
status: resolved
opened: 2026-12-05
closed: 2026-12-05
severity: medium
verification: reproduced
area: [documentation, scientific-design, validation]
guard:
normative: devguide/CHECKPOINT.md
blocked_by: []
supersedes: []
---

# Pre-pilot development checkpoint

## What

Publish the closing source and documentation on Forgejo `main`. Describe
the implemented operations and collect the tested systems, benchmarks and
runnable examples with their evidence. Record remaining work and the
researcher's decision to resume with a focused application.

## How

Cross-check public operations, replay entry points, tests, protocols and
execution receipts. Verify representative workflows against the shared data,
record the scope of the fresh evidence and preserve the accepted development
and storage workflow.

## Acceptance criteria

- Publish a capability reference, sample-case catalogue and restart checkpoint.
- Use traceable evidence for the tested cases and identify outstanding issues.
- Verify local and remote `main` and report the hosted validation state.

## Outcome

The published [checkpoint](../CHECKPOINT.md) records the remaining owner
issues and the shift to an application pilot. The [capability reference](../CAPABILITIES.md)
and [sample cases](../COOKBOOK.md) connect available operations and executable
recipes to their original evidence. The documentation check covered 55 public
callable operations, all 35 runnable examples and 155 new local links and
anchors. The scoped test run passed 152 tests and five representative replays
confirmed the outcomes described in the checkpoint. Final publication and
exact-head CI observations are recorded in
[AlloMT #26](https://git.uibcdf.org/MolI/allomt/issues/26).
