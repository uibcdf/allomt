---
summary: Distinguish elementary binding kinetics, equilibrium affinity and time-resolved allosteric evidence.
issue: MolI/allomt#103
status: resolved
opened: 2027-01-01
closed: 2027-01-02
severity: medium
verification: reproduced
area: [thermodynamics, kinetics, validation]
guard: tests/test_binding_rate_coupling.py::test_pinned_workbook_reproduces_the_reported_coupling_cycles
normative:
blocked_by: []
supersedes: []
---

# Interpret binding kinetics in matched allosteric conditions

## What

Separate supplied association and dissociation rates, equilibrium
affinities, apparent kinetic phases and observation time. Provide
portable examples and empirical checks in the Cookbook.

## How

Use matched-context elementary rate contrasts, log-rate and affinity
cycles, qualitative competitor models for the PSG displacement signal,
and the M2 aggregate screen. Use the existing planner for the
constructed delay test. [Executed milestones](../binding_kinetic_evidence.md)

## Why

An affinity change can conceal opposing rate effects. All 63 complete
PDZ3 cycles reconstruct, and the point contributions oppose in 22.
The M2 aggregate and PSG phases show why exit speed alone cannot
determine equilibrium affinity.

## What was refuted

Slower apparent dissociation does not imply positive equilibrium
cooperativity in the reported M2 subset. The initial-slope matched
single exponential does not preserve the reported PSG two-phase
signal later in washout.

## Scope and exclusions

PDZ3 uses the workbook and declared point-plus-error sensitivity.
PSG apparent phase ratios are contextual because the calorimetry and
kinetic temperatures differ. The M2 claims use the study's aggregate
classification. Installed, complete-suite and native provider
qualification stay with their existing owners.

## Acceptance criteria

Verify isolated and credited numerical replays, full arm coverage on
the pinned workbook and the case-specific bibliographies. Link both
examples and the receipt from the Cookbook.
