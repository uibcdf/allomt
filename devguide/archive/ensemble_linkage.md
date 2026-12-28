---
summary: Predict equilibrium linkage and test which contrasts five analytical controls distinguish.
issue: MolI/allomt#55
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [thermodynamics, validation]
guard: tests/test_ensemble_linkage.py
normative: devguide/ensemble_linkage.md
blocked_by: []
supersedes: []
---

# Does a shift in state populations imply binding cooperativity?

## What

[AlloMT #55](https://git.uibcdf.org/MolI/allomt/issues/55) implements
the [first forecast and five analytical controls](../METHOD_AUDIT.md#five-controls)
from [#54](https://git.uibcdf.org/MolI/allomt/issues/54).

## How

Condition a small discrete ensemble on occupation of two sites with
independent binding within each state. Compare the empty, singly occupied
and doubly occupied distributions. Use the previous controls to check
model scope and test both directions against the exact predictions.

## Why

In the P control the same change in occupancy is compatible with stronger,
weaker or unchanged probe binding. K changes rates at fixed equilibrium.

## What was refuted

A treated population alone cannot determine binding cooperativity across
different probes. A null equilibrium result cannot exclude kinetic change.

## Scope and exclusions

Only supplied dimensionless state preferences and probabilities enter the
forecast. Sampling, binding estimation, within-state interactions, function
and kinetic predictions remain outside this model. Keep the LandscapeMT
handoff separate from the stand-alone numerical check.

## Acceptance criteria

Verify analytical values, normalization, reciprocity, scale, permutation
and state splitting. Reject incomplete inputs. Keep the reference and
treated observations separate from forecast inputs. Demonstrate the
five contrasts without external dependencies and document provider status.

## Outcome

The [forecast](../ensemble_linkage.md) reproduces all three binding
ratios, including neutral linkage despite redistribution. The guard
also checks a four-state case, numerical range, limiting behavior and
agreement with the binding-cycle convention. The [control tests](../../tests/test_mechanism_controls.py)
verify the five distinct responses and ensure that changing an observation
leaves the prediction unchanged. The [optional provider check](../ensemble_linkage.md#landscapemt-handoff)
awaits a built LandscapeMT. Actual molecular prediction and uncertainty
calibration remain open.
