---
summary: Measure consensus and sensitivity of violin community assignments.
issue: MolI/allomt#67
status: resolved
opened: 2026-12-28
closed: 2026-12-28
severity: medium
verification: reproduced
area: [dynamics, networks]
guard: tests/test_violin_consensus.py
normative: devguide/violin_consensus.md
blocked_by: []
supersedes: []
---

# Which community assignments survive changes in the analysis?

## What

[AlloMT #67](https://git.uibcdf.org/MolI/allomt/issues/67) follows
the cutoff and edge-order sensitivity in [#66](../violin_communities.md).

## How

Use a balanced panel of mapped comparisons. Count coassignment only
where the graph connects both nodes. Compare members that differ on
one axis at a time. Keep all physical contact controls and matched changes.

## Why

The same number of communities can conceal distinct memberships.
Reanalyzing a frame provides no new independent molecular evidence.

## What was refuted

A high coassignment frequency over a subset of the maps does not
establish that a pair stays together throughout the panel.

## Scope and exclusions

Use constructed networks and the existing CPU replay. Exclude iterative
reclustering, resampling inference, new dynamics and functional validation.

## Acceptance criteria

- Separate setting, edge-order and replicate sensitivity on matched inputs.
- Check support, stable cores, split residues and direction of change
  without relying on local community labels.
- Recover the previously observed villin contrast and verify the executed
  method references in Ackredit independently of graph construction.

## Outcome

The [operation](../../src/allomt/violin_consensus.py) keeps each atom
pair's assignments and support. Complete agreement across runs defines
the cores. In the [constructed controls](../violin_consensus.md#constructed-controls)
two conditions have identical consensus matrices even though eight
pairs change in opposite directions across the two replicate labels.

On the [saved frame](../violin_consensus.md#one-villin-geometry), 76
pairs always stay together. Of 26 cutoff changes shared by the two tie
orders, 14 also occur with unit contacts and 12 occur where the contact
control stays unchanged. The single sample cannot assess replicate
variation. The [tests](../../tests/test_violin_consensus.py) also check
matched counts by enumeration, incomplete support, reordered communities,
incompatible panels, split residues and per-calculation method credit.
