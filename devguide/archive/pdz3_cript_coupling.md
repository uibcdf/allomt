---
summary: Compare frozen PDZ3–CRIPT structure-only rankings with measured distal coupling cycles.
issue: MolI/allomt#100
status: resolved
opened: 2027-01-01
closed: 2027-01-01
severity: medium
verification: reproduced
area: [communication, validation]
guard: tests/test_pdz3_cript_coupling.py::test_pdz3_cookbook_replays_frozen_scores_and_credits_the_measured_branch
normative:
blocked_by: []
supersedes: []
---

# Benchmark communication scores against PDZ3–CRIPT coupling

## What

Evaluate residue-level structural rankings against published domain–peptide
double-mutant cycles. Preserve the benchmark as an executable tutorial.

## How

Freeze the structural scores and coverage before opening the numerical
workbook. Reconstruct the four-affinity cycle for each peptide perturbation,
then compare the matched distal set against distance and graph controls.
The [Cookbook tutorial](../pdz3_cript_coupling.md) documents the sources,
selections, controls, replay and interpretation.

## Why

The P−3 and P−2 panels each yield 22 eligible substitutions. All 63 complete
cycles reproduce the author's signed coupling calculation. Unweighted
contacts or Cα distance give the highest descriptive rank association in
each of the six comparisons.

## What was refuted

The two frozen correlation-weighted scores failed to outperform all
simple controls on either peptide and at any tested cutoff. The result
provides a benchmark for Fig. 5's distance comparison and for subsequent
route methods, within the observed isolated-domain construct.

## Scope and exclusions

The benchmark uses a single crystallographic template. It keeps the
F337W template difference, contact exclusions and exposed F400A outcome
explicit. The PSG context requires compatible structural and experimental
inputs before model transfer can be assessed.

## Acceptance criteria

Replay the original frozen forecast and coupling evaluation, retain hashes
and branch-specific attribution, and link the tutorial from the Cookbook.
The regression guard checks ranks and attribution from the pinned inputs.
