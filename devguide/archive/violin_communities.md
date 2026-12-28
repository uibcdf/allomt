---
summary: Compare dynamic communities and bridging residues against contact-only controls.
issue: MolI/allomt#66
status: resolved
opened: 2026-12-28
closed: 2026-12-28
severity: medium
verification: reproduced
area: [dynamics, networks]
guard: tests/test_violin.py
normative: devguide/violin_communities.md
blocked_by: []
supersedes: []
---

# What changes when the same contact network supports different motions?

## What

[AlloMT #66](https://git.uibcdf.org/MolI/allomt/issues/66) implements
the graph comparison in the [violin model review](../research/violin_model.md).

## How

Use weighted shortest paths on undirected physical contacts, iterative
edge removal and modularity on the original graph. Compare membership,
intercommunity edges and split residue representatives. Repeat using
unit contact weights.

## Why

A route between selected endpoints cannot describe membership changes
throughout a protein. Physical topology can itself create communities.

## What was refuted

An endpoint of a crossing edge need not be a residue with its backbone
and side chain in different communities.

## Scope and exclusions

Use analytical controls and small Gaussian network models on saved
coordinates. Exclude new molecular simulation, kinetic interpretation,
a PKA reproduction and claims of functional validation.

## Acceptance criteria

- Check weighted splitting, modularity, ties and correspondence on
  independently verifiable graphs, including unsupported nodes.
- Distinguish within-residue splits and intercommunity links and verify
  membership changes independent of community numbering.
- Verify the contact baseline, an ElastNetMT replay and branch-specific
  Ackredit records.

## Outcome

The [comparison](../../src/allomt/violin.py) retains signed contact
evidence, every graph split and the ties at each removal. The
[controls](../violin_communities.md#controls-at-fixed-contacts) move
four pairs together and four apart at fixed contacts. Group 13 loses
its split while every node remains on a crossing edge. Uniform
cross-group correlations give two different partitions with equal Q.

In the [saved frame](../violin_communities.md#saved-villin-frame),
changing the GNM cutoff affects 46 or 89 of 630 pairs depending on
the edge tie order. Just 26 changes agree in direction. This input
supports a sensitivity check only. The [tests](../../tests/test_violin.py)
also check modularity against direct sums, identity under reindexing,
missing support and the separation of AlloMT and ElastNetMT credit.
