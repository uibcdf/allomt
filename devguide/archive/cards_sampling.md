---
summary: Test CARDS synchrony and estimate sampling spread across independent trajectories.
issue: MolI/allomt#64
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [dynamics, statistics]
guard: tests/test_cards_sampling.py
normative: devguide/cards_sampling.md
blocked_by: []
supersedes: []
---

# Does dihedral synchrony depend on how trajectories are paired?

## What

[AlloMT #64](https://git.uibcdf.org/MolI/allomt/issues/64) follows the
[dihedral-pair analysis](../cards.md). Compare one prespecified score
against a null preserving within-trajectory dependence. Estimate its
sampling spread from independent trajectories.

## How

Permute whole second-dihedral traces between exchangeable replicates.
Separately, resample paired trajectories with replacement and recompute
the pooled waiting times, regime assignments and correlations.

## Why

Two dihedrals can share the same time course in every replicate. A high
score alone cannot tell whether their original pairing matters.

## What was refuted

Shuffling individual frames would destroy the bursts that define the
dynamical regimes. Preserve the order within every input trajectory.

## Scope and exclusions

Use small controlled examples and exact enumeration within explicit
budgets. Exclude tests on a single trajectory, molecular validation,
residue ranking, causality and equilibrium claims.

## Acceptance criteria

- Verify the null against direct enumeration and the uncertainty against
  a brute-force bootstrap with recomputation of the dynamics.
- Keep unavailable, constant and over-budget results distinguishable.
- Check replicate count and sampling cadence, inspect the scientific
  credit captured by Ackredit and test the offline example.

## Outcome

[The controls](../cards_sampling.md#what-the-controls-show) give the same
SS of zero and DD of one for two six-trajectory designs. Only one has a
unique maximizing pairing. With a common schedule all 720 pairings tie.
The displaced-pause control has DD of 0.7501 and bootstrap SD of 0.1772.
The binary entropy and binomial checks verify the tail and sampling
distribution independently. Coarser recording removes either the common
intervals or the variation in regime labels.

[The implementation](../../src/allomt/cards_sampling.py) caches marginal
core visits and pools contingency tables under permutation. Bootstrap
draws refit the regimes. Direct reanalysis confirms all seven terms.
The [tests](../../tests/test_cards_sampling.py) also distinguish missing
from constant draws and check branch-specific Ackredit capture. The
[peptide replay](../../tests/test_cards.py) preserves its descriptive
score and receives no between-trajectory inference at either core width.
