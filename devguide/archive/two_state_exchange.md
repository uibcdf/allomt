---
summary: Compare stationary populations and relaxation times from paired two-state rates.
issue: MolI/allomt#58
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [kinetics, validation]
guard: tests/test_two_state_exchange.py
normative: devguide/two_state_exchange.md
blocked_by: []
supersedes: []
---

# Can an intervention change exchange while leaving occupancy fixed?

## What

[AlloMT #58](https://git.uibcdf.org/MolI/allomt/issues/58) follows
the [five controls](../METHOD_AUDIT.md#five-controls) and
[fluctuation comparison](../reporter_fluctuations.md). The researcher
asked to continue with kinetic allostery during infrastructure recovery.

## How

Compose two [directed rate comparisons](../state_kinetics.md). Use
a closed, reversible, time-homogeneous two-state model to compare the
stationary fraction at the forward destination and the time for a
perturbation to relax. Evaluate a transient from a common initial fraction.

## Why

A single forward rate can change while the ratio or sum of rates stays
fixed. Separate the two questions and keep cases with inadequate evidence
visible.

## What was refuted

The K control refutes both the claim that the stationary fraction
determines the relaxation time and the claim that a faster forward
rate must increase the stationary fraction. Even the sign of the
transient contrast changes with the preparation.

## Scope and exclusions

Use supplied conformational transition rates only. Leave trajectory
analysis, fitting and state identification with LandscapeMT. No GPU work.
A comparison with estimates derived from the same populations is a
consistency check. It cannot independently validate the kinetic model.

## Acceptance criteria

- For rates (1, 3) per second, recover a stationary fraction of 1/4
  and relaxation time of 1/4 s. Swapping the rates gives 3/4 at fixed
  time. Scaling both fourfold gives 1/16 s at fixed occupancy.
- Check mixed and null cases, matched contexts, missing rates, sensitivity
  bounds and declared margins. Preserve provenance and dependencies.
- Check a finite-time contrast with matched initial conditions against an
  independent calculation and document the limits of inference.

## Outcome

The [offline controls](../two_state_exchange.md#offline-checks) reproduce
the population, relaxation, combined, null and incomplete cases. At
ln(2)/4 seconds from a common start in A, the change for K is +7/64.
The [guard](../../tests/test_two_state_exchange.py) checks 81 transient
fractions by Poisson uniformization and the extrema across all 16 corners
of a four-rate rectangle at three starting fractions.

A separate SciPy 1.18.1 check used the second component of
`[1 − x, x] expm(t Q)` with rows `[−a, a]` and `[b, −b]` of Q.
The rates independently took values 0.125, 0.5, 1, 3, 8 and 32 per
second. Delays were 0, 1e−9, 0.032, 0.5, 2 and 10 seconds, and starting
fractions were 0, 0.125, 0.25, 0.5 and 1. The maximum absolute error
across 1,080 predictions was 1.15e−14 rounded up. No new dependency.

Rounding the rate sum before division could invert nearly coincident
bounds. The implementation now rounds the stationary ratio once and
includes the point in the finite-time envelope. The guard retains both
cases. A separate sweep passed 8,000 comparisons with adjacent floating
point bounds on the entry rate.

The [Aurora A replay](../state_kinetics.md) uses exit rates derived
from equilibrium estimates. It checks consistency only. Independent
time-resolved validation and tests of hidden states remain open.
