---
summary: Compare supplied conformational rates and dwell times across an intervention.
issue: uibcdf/allomt#7
status: active
opened: 2026-12-03
closed:
verification: inspected
area: [scientific-design, p03]
guard:
normative:
blocked_by: []
supersedes: []
---

# Conformational kinetics for allosteric design

## What

Interpret an intervention's effect on a declared conformational transition or
state lifetime. Carry the result with the population, affinity and functional
evidence available for the same design question.
[AlloMT #7](https://git.uibcdf.org/MolI/allomt/issues/7)

## How

Compare matched rate or dwell estimates in explicit canonical time and rate
units. Retain direction, uncertainty and any derivation. Match the population
state to the relevant kinetic endpoint and keep the order of each transition.
[Kinetic comparison and replay](../state_kinetics.md)

## Why

Whether a state is more populated and how long the receptor spends in it are
separate design questions. An estimate of the rate of entry or exit adds
mechanistic information when the assays and state definitions align.

## What was refuted

For the published Aurora A comparison, the input range for the entry-rate
change crosses zero. The exit rate and dwell estimate derive from the
two-state model that also uses the population data. The report retains this
evidence dependence with the estimate sources.

## Scope and exclusions

Consume published or provider-supplied rates and mean conformational dwell
times. General estimation from trajectories or raw fluorescence,
free-energy barriers and ligand-binding kinetics retain their respective
provider routes.

## Acceptance criteria

- Compare matched endpoints and reject incompatible rates, dwell times or
  directed transitions.
- Preserve incomplete evidence, signed changes, uncertainty and derivations.
- Reproduce the published Aurora A results and link both transition
  directions and the dwell change to the active-loop population comparison.
