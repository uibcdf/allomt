---
summary: Compare same-frame route support with a paired pocket-accessibility baseline.
issue: uibcdf/allomt#23
status: open
opened: 2026-12-05
closed:
severity: medium
verification: asserted
area: [scientific-design, p01, p07, p08]
guard:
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
