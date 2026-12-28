---
summary: Audit implemented methods and choose a resource-aware benchmark across mechanisms.
issue: MolI/allomt#54
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: measured
area: [design, validation]
guard:
normative: devguide/METHOD_AUDIT.md
blocked_by: []
supersedes: []
---

# Which questions can AlloMT answer across mechanisms?

## What

[AlloMT #54](https://git.uibcdf.org/MolI/allomt/issues/54) follows
[#3](https://git.uibcdf.org/MolI/allomt/issues/3). The researcher raised
the concentration of recent work on two systems, the maturity of
LandscapeMT and the likely cost of generating molecular trajectories.

## How

Compare the public operations and examples with the scientific objectives,
representative studies and the providers' published source. Inspect local
capacity, existing inputs and the cost of testing each hypothesis.

## Why

More variants of one comparison can leave separate physical questions
untested. A decision to simulate needs both an observable and a budget.

## What was refuted

The population comparator needs both estimates. The [baseline inventory](../METHOD_AUDIT.md)
separates this comparison from a conditional prediction. A small protein
with implicit solvent also need not be cheaper on the available CPU.

## Scope and exclusions

Keep the experimental mask and the completed mechanical controls under
[#41](https://git.uibcdf.org/MolI/allomt/issues/41). Limit integration
to a short CPU timing check after the researcher's resource question.
Discard coordinates. Exclude production runs and provider changes.

## Acceptance criteria

Publish a method inventory, the five synthetic contrasts, a first forecast
with an independent validation path and a costed decision on simulation.
Update the roadmap and the design record.

## Outcome

The [R15 priorities](../ROADMAP.md#current-scientific-priorities) start
with redistribution and a kinetic counterexample. Two passes of the
[timing check](../simulation_budget.md) favored explicit solvent over
OBC2 for the particular villin fixture. Keep the data and budget
decisions conditional on the observable. A native build remains necessary
for the LandscapeMT check. The review leaves scientific validation open.
