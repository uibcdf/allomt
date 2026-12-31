# Does the sign of linkage survive population uncertainty?

[Example](../examples/check_linkage_population_bounds.py) ·
[Regression tests](../tests/test_ensemble_linkage_sensitivity.py) ·
[AlloMT #86](https://git.uibcdf.org/MolI/allomt/issues/86)

`assess_ensemble_linkage_sensitivity` evaluates the effect of changing
ligand-free conformational populations while holding the binding factors
fixed. Supply the start and end population of each state on one common
axis. The admissible populations are all convex mixtures of these two
complete vectors. A state can have zero probability at either endpoint.

## Interpret the result

Keep the binding context, state definitions and ligand preferences the
same at both endpoints. Each population vector must independently sum
to one within 10⁻¹². The operation normalizes that roundoff and preserves
the supplied vectors and their provenance.

- `endpoint_ratios` contains the two dimensionless association ratios in
  input order, rounded to the nearest float.
- `association_bounds` is the tightest enclosure in positive finite
  binary64 numbers. An extremum outside this range raises a value error.
- `direction` is `enhanced` if all allowed populations yield a ratio
  greater than one or `weakened` if all yield less than one. It is
  `neutral` when the ratio is identically one and `unresolved` when the
  range reaches or crosses one otherwise. The decision uses exact
  comparisons even when an endpoint ratio rounds to one.

The set is a segment in the population simplex. One mixing fraction
changes all state populations together. To use a segment as an uncertainty
statement, justify both endpoints and why their mixtures cover the
population scenarios of interest. Its bounds apply conditionally to
this set and the binding factors. Population estimates, time-series
uncertainty and equilibrium diagnostics remain LandscapeMT work.
[LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7)

## Reproduce the three-state case

```bash
PYTHONPATH=src python -B examples/check_linkage_population_bounds.py
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_ensemble_linkage_sensitivity.py
```

Use the [sampling control](linkage_sampling.md) with binding factors
(1, 4) for A, (4, 1) for B and (16, 16) for C. Keep the same A and B
population and vary C's mass `c`. The association ratio is

```text
(4 + 252c) / (2.5 + 13.5c)^2
```

It equals one at `c = 1/81` and `c = 1`. For masses strictly between
the two roots, association is enhanced. The maximum is 49/24 at
`c = 29/189`. Even with the known equilibrium case as the upper-mass
endpoint, the maximum ratio can exceed the equilibrium endpoint's 1.94115.

| Admissible C mass | Ratio enclosure, rounded for display | Direction |
| --- | --- | --- |
| [0, 1/128] | [0.64000, 0.87925] | Weakened |
| [0, 1/4] | [0.64000, 2.04167] | Unresolved |
| [1/32, 1/4] | [1.39095, 2.04167] | Enhanced |
| [1/4, 1/2], with C preferences (5.5, 5.5) | [1.00000, 1.07031] | Unresolved |

The fourth case touches neutrality exactly at the first endpoint. The
tests also place two weakened ensembles at either end of a segment with
enhancement inside, and two neutral pure-state ensembles at either end
with weakening inside. These controls expose failures of endpoint-only
scans. Additional checks cover joint-axis reversal, reciprocity, scale
invariance, invalid mass, overflow and a direction whose endpoint ratios
round to one.

## Calculation and attribution

With mixing fraction `t`, each normalized moment `M = E[m]`,
`P = E[p]` and `J = E[mp]` is affine in `t`. The association ratio is
`J / (M P)`. For a candidate ratio `q`, the sign of `J − q M P`
indicates which side of `q` the ratio occupies because `M P` is
positive throughout the segment. The residual is a quadratic. Its
extrema on [0, 1] occur at the endpoints and, when applicable, its
interior vertex. Exact rational comparisons to one determine
direction. Searching positive floating-point thresholds with the same
comparisons yields outward-rounded bounds without sampling the segment.

The model uses the existing ligand-dependent reweighting criterion
from [Motlagh and Hilser (2012)](https://doi.org/10.1073/pnas.1120519109).
The quadratic comparison is a derivation for this input geometry.
The synthetic controls contribute no external data reference. The
Ackredit regression checks all four successful cases and a rejected input
in the caller's session.
