---
summary: Select candidate exposures against joint functional and conformational goals.
issue: uibcdf/allomt#9
status: active
opened: 2026-12-03
closed:
verification: inspected
area: [scientific-design, p05]
guard:
normative:
blocked_by: []
supersedes: []
---

# Joint functional and conformational candidate selection

## What

Decide whether a molecule at a declared exposure meets both functional and
conformational goals. [AlloMT #9](https://git.uibcdf.org/MolI/allomt/issues/9)

## How

Compose the functional dose and conformational selectors behind one public
operation. The objective supplies the shared construct, biological conditions
and exact dose pair. Carry both reports, the compatibility findings and any
optional affinity, site and pose evidence. [Joint selection contract](../allosteric_selection.md)

## Why

Allosteric design can require a functional effect and a change in state
population or kinetics at the same exposure. Combining a favorable result
from each assay requires adequate support for their shared context.

## What was refuted

The published mGluR2 calcium and occupancy assays use different biological
preparations and different modulator concentrations. Their paired literature
discussion does not establish a same-exposure candidate decision.
[Primary report](https://doi.org/10.7554/eLife.78982)

## Scope and exclusions

Apply a fixed exposure and one functional and conformational objective.
Pharmacophore and binding providers supply their own scientific results.
The selection interprets the supplied effects and can retain the provider
evidence with its original conditions and provenance.

## Acceptance criteria

- Check compound, preparation, probe, units and both concentrations before
  using a branch's decision to qualify a candidate.
- Retain missing or incompatible evidence and all available interval decisions.
- Reproduce selection with matched analytic inputs and explain the mismatch
  between the published mGluR2 assays.
