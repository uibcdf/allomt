---
summary: Compare supplied conformational populations and connect compatible design evidence.
issue: uibcdf/allomt#6
status: resolved
opened: 2026-12-03
closed: 2026-12-03
verification: reproduced
area: [scientific-design, p03]
guard: tests/test_state_population.py
normative:
blocked_by: []
supersedes: []
---

# Conformational populations for allosteric design

## What

Quantify how adding a modulator changes the population of a declared
conformational state. Retain the available affinity and functional evidence
when designing for that state. [AlloMT #6](https://git.uibcdf.org/MolI/allomt/issues/6)

## How

Compare supplied estimates for the same state and context using enclosing
bounds. Join evidence for the same design question using declared identities
and conditions. Use published estimates of both Aurora A activation-loop
populations with and without TPX2 for a reproducible check.
[Population comparison and report](../state_populations.md)

## Why

A design objective can specify a desired conformational population. A measured
or estimated population shift addresses that objective with a named state,
perturbation and uncertainty. Affinity and functional readouts carry their
own assay meanings and inform the same question when comparable.

## What was refuted

The Aurora A affinity and population examples use different reporter
constructs and assay conditions. The replay records that incompatibility at
the evidence boundary. The fitted population estimates also show why the
source values should be retained separately.

## Scope and exclusions

Consume supplied state estimates and existing affinity and functional
comparisons. Trajectory-based state estimation and kinetics retain their
provider coordination with LandscapeMT.

## Acceptance criteria

- Report a signed difference and bounds for matched estimates. Retain
  unresolved or missing outcomes and reject invalid fractions or contexts.
- Reproduce the two published Aurora A contrasts and their sensitivity
  ranges with the versioned inputs.
- Preserve the evidence from all three channels on their original scales
  and diagnose incompatible identities or missing contrasts.

## Technical closeout

The source replay at `1472600` reproduced a 10 percentage point increase for
the active loop and a 6 percentage point decrease for the inactive loop. The
propagated sensitivity ranges agreed with an independent calculation. The
same run preserved the published affinity cycle with incompatible context
and marked the functional comparison missing. A different session unit
policy reproduced the report byte for byte.
[Executed replay](../validation/aurora_a_population_execution.json)

The focused suite passed 52 tests. The durable controls check directional
decisions across the full population interval, incomplete and incompatible
records, and compatible joins that retain each channel's source and unit.
[Regression guard](../../tests/test_state_population.py)
