---
summary: Execute ten validation studies with independent allostery evidence.
issue: MolI/allomt#92
status: partial
opened: 2026-12-31
closed:
severity: medium
verification: reproduced
area: [validation, thermodynamics, dynamics, communication]
guard: tests/test_independent_validation_cases.py::test_laci_point_gain_does_not_clear_the_resampling_margin
normative:
blocked_by: [MolI/allomt#88, MolI/landscapemt#7]
supersedes: []
---

# Independent validation round

## What

Expand the validation of complementary methods beyond the five completed
development cases. Use protected evaluation splits, positive and negative
findings, and explicit data or provider coverage.

## How

The [case record](../independent_validation.md) lists input identities,
criteria, executed comparisons and reproduction commands. The completed
parts are target retrieval, paired functional transfer, a distinct kinetic
perturbation, route ranking against independent amide measurements, and
structural recovery on two complete paired cases plus a budget-limited case.

## Why

Different observables test different claims. A structural reporter can
discriminate between residue nominations. Equilibrium linkage, kinetic
mechanisms and assembly activity require their own evaluation inputs.

## What was refuted

The paired LacI point improvement alone did not meet the uncertainty
criterion. Weighted PDZ2 current did not beat unit current for the
reserved endpoint. Contact degree performed better in that panel.
The chosen CARDS reporters had inadequate shared regime variation and
GCK could not repeat the covariation comparison across clades.

## Scope and exclusions

The cases use existing published measurements and simulations. The PFK
detector ran, while the complete paired mechanical comparison exceeded
the shared CPU budget. Maintain source and provider provenance with
each case. This checkpoint supplies no installed-release qualification.

## Acceptance criteria

Receive a working LandscapeMT artifact and compare basin estimates with
known support. Reserve independently calibrated conditional binding and
assembly activity measurements with matched experimental conditions.
For CARDS, find a paired dataset with both temporal regimes on common
frames at the chosen cadence. For covariation, require independently
usable alignment support and a common comparison cohort before claiming
replication.
