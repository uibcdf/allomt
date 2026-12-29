---
summary: Test thermodynamic linkage among three sites against a pairwise prediction and separate evidence for paths.
issue: MolI/allomt#75
status: resolved
opened: 2026-12-29
closed: 2026-12-29
severity: medium
verification: reproduced
area: [thermodynamics, networks]
guard: tests/test_three_site_linkage.py
normative: devguide/three_site_linkage.md
blocked_by: []
supersedes: []
---

# Can the third site change the coupling of the other two?

## What

[AlloMT #75](https://git.uibcdf.org/MolI/allomt/issues/75) follows the
[method review](../METHOD_AUDIT.md) and [#74](../pdz2_contrast.md).
Measure linkage at fixed occupancy of a third site. Explain what
evidence it supplies for a residue communication path.

## How

Use distinguishable binary sites and one equilibrium context. Reserve
the weight for triple occupancy. Predict it from the remaining seven
weights under pairwise interactions. Compare all eight weights and
the three conditional cycles using [microstate factorization](https://doi.org/10.1007/s00285-020-01540-8)
and the [two-site convention](../thermodynamic_coupling.md). Test
a separate communication graph and same-frame support with the existing
route operations.

## Why

The [two-site prediction](../ensemble_linkage.md) cannot express how
a third site changes a pair interaction. The [Abl controls](../ensemble_site_relay_panel.md)
also show the need to test what an entire pathway adds over a shared edge.

## What was refuted

A shift in joint occupancy need not reflect a three-site interaction.
A pairwise model can have strong coupling of its own. A thermodynamic
factor alone supplies no contact or propagation information.

## Scope and exclusions

Use analytical controls and already available structural evidence.
Exclude new simulations, binding calculations, inference of microscopic
weights from bulk data, mechanism identification and causal path claims.

## Acceptance criteria

- Predict without seeing the triply occupied weight. Recover a neutral
  three-site factor for a pairwise system, a reversal and an isolated
  effect in the other controls. Verify all choices of conditioning site.
- Preserve units and source context. Test scales, permutations, invalid
  support, the two-site convention and Ackredit branch isolation.
- Document the cases and runnable path comparison, including a control
  with the same marginal contact frequencies and different route support.

## Outcome

The [seven analytical cases](../three_site_linkage.md#test-cases) recover
the unit factor under pairwise additivity. With the same seven input
weights, changing the withheld value from 18 to 4.5 reverses the AB
association ratio from 2 to 0.5 upon binding at C. A separate mixture
of independent binding models gives an effective factor of 0.896.
The [tests](../../tests/test_three_site_linkage.py) also check permutations,
scales, separate binding cycles, a nondefault unit policy and method
credit in a session shared with the path search.

The [route example](../communication_routes.md) gives family support
of one and zero with identical edge frequencies. The [graph test](../../tests/test_communication.py)
checks both rank orders, signed steps and surviving alternatives.
The six checksums in the [Abl protocol](../ensemble_site_relay_panel.md#replay)
passed and the report matched the [archived SHA-256](../validation/ensemble_site_relay_panel_execution.json).
The complete routes and a single shared edge still agree on all four
resolved structural cases. Functional validation remains open.
