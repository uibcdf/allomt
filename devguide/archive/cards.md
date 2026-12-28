---
summary: Resolve structural and disorder-mediated correlations between dihedrals with CARDS.
issue: MolI/allomt#63
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [dynamics, statistics]
guard: tests/test_cards.py
normative: devguide/cards.md
blocked_by: []
supersedes: []
---

# How much dihedral coupling involves changes in disorder?

## What

[AlloMT #63](https://git.uibcdf.org/MolI/allomt/issues/63) addresses
the [dynamic allostery question](../METHOD_AUDIT.md#questions-observables-and-gaps)
with [CARDS](https://doi.org/10.1021/acs.jctc.6b01181).

## How

Assign rotameric cores with periodic buffers. Estimate persistence and
exchange times from observed transitions. Resolve structural, mixed and
dynamic information terms between pairs, preserving coverage and provenance.

## Why

Populations and individual transition frequencies can hide correlated
bursts. The [earlier comparison](../reporter_dependence.md) measures dependence
between supplied labels but cannot assign dynamical regimes.

## What was refuted

The two burst controls have equal rotamer frequencies and transition
counts. Aligning the bursts changes DD from zero to one without changing SS.

## Scope and exclusions

Implement the dihedral-pair method from the scientific description.
Exclude causal interpretation, residue ranking, new molecular simulations,
absolute entropy and any claim of experimental prediction.

## Acceptance criteria

- Test angular wrapping, buffers, time classification, segment boundaries
  and the four normalized contributions independently.
- Keep incomplete observations visible and record the executed criteria
  through Ackredit.
- Run a saved pentalanine example with MolSysMT and verify geometry,
  identity and sensitivity to the analysis settings.

## Outcome

The [implementation](../../src/allomt/cards.py) recovers the five
[controls](../cards.md#five-analytical-controls). The tests exercise
wrapped buffers, incomplete dwells, separate segments, both thresholds,
capacity normalization, constant labels and actual Ackredit capture.

The [saved replay](../cards.md#saved-pentalanine-replay) reproduced
50,000 MolSysMT angles using MDTraj. Recomputing waits by direct lookup,
using exponential densities and calculating information from marginal
and joint entropies reproduced 442 channel estimates across both widths.
This includes the separate structural estimate on all assigned frames.
Eight terms lacked common intervals. No pair had two varying disorder
labels. The example illustrates insufficient support for that question.
