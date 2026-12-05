---
summary: Compare same-frame route support with a paired pocket-accessibility baseline.
issue: uibcdf/allomt#23
status: resolved
opened: 2026-12-05
closed: 2026-12-05
severity: medium
verification: reproduced
area: [scientific-design, p01, p07, p08]
guard: tests/test_ensemble_site_panel.py
normative:
blocked_by: []
supersedes: []
---

# Benchmark for state-dependent pocket decisions

## What

Use frozen structural cases to compare same-frame pocket and route support
with the same observed accessibility criteria alone.
[AlloMT #23](https://git.uibcdf.org/MolI/allomt/issues/23) ·
[Design discussion #3](https://git.uibcdf.org/MolI/allomt/issues/3)

## How

Nominate a fixed pocket and paths from one structure per receptor system.
Evaluate paired calls in separate deposits. Include exposed and structurally
incompatible references and analytic controls for separated or missing
observations.

## Why

A geometry-only call can select a pocket whose declared route is present at
another time. A joint criterion may also decrease decision coverage.

## Scope and exclusions

Compare structural opportunities under declared criteria. TopoMT supplies
pockets and MolSysMT supplies structures and contacts. Structural references
cover deposited conformers. Analytic controls exercise decision behavior.

## Acceptance criteria

Report method agreement, coverage and paired disagreements by cohort.
Preserve unresolved or failed runs. Reproduce outcomes from pinned
inputs and preserve the report with its provenance.

## Technical closeout

Both methods made four correct calls with full coverage on the two
structural systems. Both template routes remained supported in all four
deposits, so the structural references only discriminated pocket
availability. The same-frame rule rejected the analytic separated-frame
case and retained the withheld-route uncertainty at `[0, 0.5]`. The
baseline accepted both controls. The unresolved reference stays visible
and outside the correctness denominator.

The declared PDB inputs and report were verified from the shared data
root. Two executions from the exact source archive produced identical
report bytes. The 46 scoped tests passed. The next experimental comparison
needs references for differences in route support among available pocket
frames.
[Panel and scope](../ensemble_site_panel.md) ·
[Execution receipt](../validation/ensemble_site_panel_execution.json)
