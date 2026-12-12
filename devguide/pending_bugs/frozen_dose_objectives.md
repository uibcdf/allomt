---
summary: Keep scored dose objectives fixed across reports and panel references.
issue: MolI/allomt#29
status: active
opened: 2026-12-11
closed:
severity: high
verification: reproduced
area: [dose-selectivity, decision-panel]
guard:
normative:
blocked_by: []
supersedes: []
---

# Frozen dose objectives

## Reproduction

At commit `205384f`, a comparator response of 0.5 met a maximum of 1.
Replacing the entry in the objective's contexts with a maximum of 0.25
also changed the objective in the report. The panel accepted the old
decision under the new threshold. A fresh score failed.

[Reproduction and scope](https://git.uibcdf.org/MolI/allomt/issues/29)

## Diagnosis

The constructor copies its input dictionaries. The problem is the
writable mapping exposed by the frozen objective itself. The panel
compares the retained objectives when pairing reports with references.

## Acceptance criteria

Prevent edits to both context and target-state mappings. Reject a report
scored under the old threshold when evaluating the tighter reference.
Retain replacement of whole objectives and JSON export.
