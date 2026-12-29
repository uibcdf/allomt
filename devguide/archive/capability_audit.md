---
summary: Map the research objectives to executable capabilities, defects and evidence gaps after #75.
issue: MolI/allomt#76
status: resolved
opened: 2026-12-29
closed: 2026-12-29
severity: medium
verification: measured
area: [science, validation]
guard:
normative: devguide/CAPABILITY_AUDIT.md
blocked_by: []
supersedes: []
---

# Capability and evidence audit

## What

[AlloMT #76](https://git.uibcdf.org/MolI/allomt/issues/76) reviews which
research questions AlloMT can answer at bdb29a7 and which remain open.

## How

The [gap map](../CAPABILITY_AUDIT.md) compares N01–N13 and P01–P10
with public operations, example scripts, receipts and provider boundaries.
The [execution record](../validation/capability_audit/README.md) includes
the source revision, inventory, test selection, data pins and outcomes.

## Why

The earlier method inventory predates the latest motion, route and linkage
work. Choosing the next method needs evidence about what changes a decision.

## What was refuted

All 72 exported functions ran in the instrumented selection. The controls
in [#77–#81](../CAPABILITY_AUDIT.md#corrections-to-make-first) still exposed
two numerical errors and three input validation gaps. The original Abl
replay matched its receipt, with identical decisions for the relay and
full paths. It supplies no evidence of extra predictive value from the
intermediate residues.

## Scope and exclusions

Review the checkout, its evidence and its integration boundaries. Keep the
scientific implementation unchanged.

## Acceptance criteria

The [dated inventory](../validation/capability_audit/operations.csv) maps
each exported function to the catalogue. The audit records the remaining
outcomes for all 23 objectives and [prioritized checks](../CAPABILITY_AUDIT.md#proposed-work-order).
The five fixes remain with their own issues. Work selection stays open
under [#3](https://git.uibcdf.org/MolI/allomt/issues/3).
