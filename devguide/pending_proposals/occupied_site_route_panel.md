---
summary: Test route discrimination among experimentally occupied allosteric pockets.
issue: uibcdf/allomt#24
status: open
opened: 2026-12-05
closed:
severity: medium
verification: asserted
area: [scientific-design, p01, p07, p08]
guard:
normative:
blocked_by: []
supersedes: []
---

# Route discrimination among experimentally occupied sites

## What

Compare predicted support for a structural route among deposits in which a
ligand is observed in the same pocket. Account for definite calls, reference
agreement and missing route observations within the accessible cohort.
[AlloMT #24](https://git.uibcdf.org/MolI/allomt/issues/24)

## How

Use the Abl myristoyl pocket and the C-terminal αI/αI′ rearrangement.
Nominate the route in the myristoyl template using the declared relay geometry,
then evaluate inhibitor and activator deposits and a fragment with unresolved
tail coordinates.

## Why

Ligand occupancy alone identifies the site. Both activators and inhibitors
can bind there, creating a contrast for an additional structural criterion.

## Scope and exclusions

Assess one published structural hypothesis in a controlled set of deposited
conformers. MolSysMT supplies molecular correspondence and geometry.
Functional context remains linked to the literature.

## Acceptance criteria

Preserve the same availability evidence across the two methods, separate
coverage from agreement within the accessibility cohort and reproduce
the results with exact input and output hashes.
