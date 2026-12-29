---
summary: Test PDZ2 community changes on withheld runs and compare Val9 with geometry-matched controls.
issue: MolI/allomt#72
status: resolved
opened: 2026-12-28
closed: 2026-12-29
severity: medium
verification: reproduced
area: [dynamics, networks]
guard: tests/test_pdz2_holdout.py
normative: devguide/pdz2_holdout.md
blocked_by: []
supersedes: []
---

# Which changes recur on withheld PDZ2 runs?

## What

[AlloMT #72](https://git.uibcdf.org/MolI/allomt/issues/72) follows
[the pooled comparison](../pdz2_motion.md). Measure transfer of directed
community changes and compare the local stiffness response at Val9
with a control on each geometry.

## How

Use the [same 40 runs](../pdz2_sampling.md). In each system use odd
runs for discovery and even runs for evaluation. Cross 7 and 8 Å
with both removal orders. Freeze the shared discovery contacts for
evaluation. Separately vary contacts by system and subset. Include
unit-contact controls. Retain all six consensus classes.

Before examining responses, match a residue by distances to both
lysines (within 3 Å each) and degrees (within two at both cutoffs).
Use the closest match by squared differences scaled by these margins.
Exclude residues within two sequence positions of Val9 or within 8 Å
of either reporter. Break ties by residue number. Keep missing matches.

## Why

A pooled partition can look stable across settings while depending on
which runs enter the mean. A local perturbation can also resemble a
perturbation at a comparably connected residue.

## What was refuted

The unit-contact control on a shared graph is invariant by design.
Agreement between the pooled maps and a split using pooled contacts
would reuse evaluation data during contact selection.

## Scope and exclusions

The complete dataset has already been examined. Treat this as an
internal stability analysis. Pair counts share residues and maps.
Exclude new simulation, independent biological validation, statistical
significance, mutation, affinity and equilibrium claims.

## Acceptance criteria

- Check matched settings and disjoint samples, changes in direction,
  absent support, empty candidate sets and contact selection.
- Verify molecular inputs, credit for each executed branch, tie and
  missing-match handling, and comparable perturbation responses.
- Publish reproducible test cases with numerical evidence, limits
  and instructions for lightweight and full replay.

## Outcome

The [case catalogue](../pdz2_holdout.md) documents both branches and
their [seven tables](../validation/pdz2_holdout/). Recombining the
subsets recovers the shared contacts from #71. With frozen contacts,
zero of 16 unanimous changes from crystal starts repeat and NMR starts
yield no candidates. With local contacts, only Gly19–Arg51 repeats in
the weighted NMR maps. Val9 exceeds the matched control in magnitude
under doubling in 37 of 80 snapshots at 7 Å and 71 at 8 Å.

The [molecular tests](../../tests/test_pdz2_holdout.py) independently
reconstruct the transfer table from pair membership, vary evaluation
occupancies, recover the 320 earlier Val9 responses and check matching
under nondefault units. The [replication controls](../../tests/test_violin_consensus.py)
protect the discovery denominator against missing support and reuse of
replicate labels. [Ackredit](../scientific_credit.md#pdz2-holdout)
keeps measurement and community replay separate. A single internal
split leaves generalization and functional validation open.
