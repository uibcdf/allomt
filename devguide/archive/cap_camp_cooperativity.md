---
summary: Reproduce sequential cAMP binding and distinguish the dynamic evidence in CAP.
issue: MolI/allomt#101
status: resolved
opened: 2027-01-01
closed: 2027-01-01
severity: medium
verification: reproduced
area: [thermodynamics, validation]
guard: tests/test_cap_camp_cooperativity.py::test_statistical_factor_and_midpoint_occupancy
normative:
blocked_by: []
supersedes: []
---

# Replay the measured CAP–cAMP cooperativity and NMR comparison

## What

Produce a portable Cookbook case for homotropic cooperativity in isolated
CAP residues 1–138, with a statistical null and separate evidence from
calorimetry and NMR.

## How

Reconstruct the reported step contrasts and evaluate the sequential binding
polynomial. Use equivalent independent sites at the same free-ligand
midpoint and an unequal independent model with the same occupancy curve.
Preserve fast and slow NMR observables, the reported
conformational entropy estimates, and a fast-exchange identifiability
control. [Tutorial and replay](../cap_camp_cooperativity.md)

## Why

The reported stepwise Kd ratio of 100 is a 25-fold intrinsic weakening
under the symmetric model. The enthalpy and total entropy differences
oppose one another. Evidence of fast rigidification and the suppression
of slower exchange helps interpret the second step.

## What was refuted

Statistical multiplicity gives a stepwise ratio of four for equivalent
independent sites and cannot account for the observed ratio of 100.
The fitted binding model enriches the one-bound state with a maximum
fraction of 5/6. A relaxation fit with one rate and one fast-exchange
amplitude permits multiple excited-state fractions.

## Scope and exclusions

Use the published CAP N-terminal construct and fitted summaries.
The inspected inputs support figure-level dynamic observations. Re-fitting
individual spectra or calorimetric injections would require numerical data.

## Acceptance criteria

Reproduce the contrast, validate the occupancy and identifiability
controls, record branch-specific Ackredit and publish the tutorial,
source identities and tests.
