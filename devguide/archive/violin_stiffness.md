---
summary: Test community changes under single-residue spring perturbations.
issue: MolI/allomt#68
status: resolved
opened: 2026-12-28
closed: 2026-12-28
severity: medium
verification: reproduced
area: [dynamics, networks]
guard: tests/test_violin_stiffness.py
normative: devguide/violin_stiffness.md
blocked_by: []
supersedes: []
---

# Can a local stiffness change reorganize distant communities?

## What

[AlloMT #68](https://git.uibcdf.org/MolI/allomt/issues/68) follows the
[violin consensus analysis](../violin_consensus.md). Test a finite
mechanical perturbation at fixed network geometry.

## How

Use an ElastNetMT GNM with uniform weights. Scale the existing springs
incident on one residue, compare the all-mode correlation communities
and retain the changed contact endpoints in each model. Check a global
rescaling and the contact graph separately.

## Why

Changing the cutoff can affect both physical connectivity and motion.
Holding the contacts fixed isolates the model response to altered weights.

## What was refuted

Uniform changes of the absolute spring scale need not alter normalized
correlations. Pairs containing a modified spring endpoint cannot establish
a response outside the region being perturbed.

## Scope and exclusions

Use small Gaussian networks and one saved frame. Exclude new dynamics,
chemical mutation predictions, cooperativity estimates and functional
validation.

## Acceptance criteria

- Verify the intervention against returned force constants and fixed contacts.
- Separate unanimous changes from unstable or incomplete observations
  and identify pairs outside all affected neighborhoods.
- Check analytical cases, the pinned villin frame, the uniform and topology
  controls and the original method credit.

## Outcome

The [scan](../../src/allomt/violin_stiffness.py) reuses ElastNetMT's
spring callback and all-mode correlations. The [tests](../../tests/test_violin_stiffness.py)
check the returned operator, source indices, physical contacts, uniform
rescaling and graph comparisons. A three-node control changes the sign
of one correlation at fixed community assignment.

In the [villin replay](../violin_stiffness.md#villin-observations) the
nine outside joins after halving the weights at Lys70 share Leu42.
Leu42 and Ser43 also join after doubling the weights at Phe58.
The signed correlation changes in opposite directions in these two
experiments. Exploratory smaller changes expose the dependence of the
pair counts on intervention size. Neither the coordinates nor the
three selected positions provide evidence of a biological response.
