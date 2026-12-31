# How does missing a state change a linkage forecast?

[Executable case](../examples/check_linkage_sampling.py) ·
[Checks](../tests/test_linkage_sampling.py) ·
[AlloMT #83](https://git.uibcdf.org/MolI/allomt/issues/83)

Can additional frames or agreement across independent starts justify a
linkage prediction when one binding-relevant conformation is absent?
This control fixes the ensemble and all binding preferences before
testing sampling. It needs no molecular data or optional provider.

| State | Ligand-free fraction | Modulator association factor | Probe association factor |
| --- | ---: | ---: | ---: |
| A | 3/8 | 1 | 4 |
| B | 3/8 | 4 | 1 |
| C | 1/4 | 16 | 16 |

The factors are dimensionless. AlloMT assumes conditional independence
of the two sites within each state. The resulting
[association ratio](ensemble_linkage.md#working-model) is 4288/2209 ≈ 1.94115.
The subensemble containing A and B at equal weights gives 16/25 = 0.64.
The same binding factors thus yield opposite modulation directions.

## Reproduce

```bash
PYTHONPATH=src python -B examples/check_linkage_sampling.py
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_linkage_sampling.py
```

The independent-draw control enumerates all count vectors for 16 and
64 draws. Each forecast uses the observed fractions, with integer
multinomial weights for its probability. Compare with four runs of
equal length, each restricted to A and B with the same counts of both.
These confined runs are a constructed input with no assigned time scale.

| Total draws | Count vectors | Probability of missing C, independent draws | Probability of negative linkage, independent draws | Central 95% of point forecasts | Forecast in each confined run and after pooling |
| ---: | ---: | ---: | ---: | --- | ---: |
| 16 | 153 | 0.01002260 | 0.01002229 | [1.5200, 2.0617] | 0.64 |
| 64 | 2,145 | 1.0091 × 10⁻⁸ | 1.0091 × 10⁻⁸ | [1.7498, 2.0424] | 0.64 |

The interval is a quantile range across repeated samples of the known
ensemble. To check the adverse probability independently, observe that
for counts `a`, `b`, `c`, the sign of linkage relative to one is the sign
of `20c(a+b) − ab`. At both budgets, any visit to C makes the sign
positive when A or B is also sampled. With C absent, both A and B must
appear to give a negative call. The exact probability of that event is
`(3/4)^n − 2(3/8)^n`. Singleton support yields neutral linkage.

The confined runs have zero unassigned observations and zero variance in
their forecasts. They still miss a state with 25% equilibrium occupancy.
Their reported ratio describes the observed subensemble. With known basin
definitions, report a missing visit separately from an unassigned sample
and defer a full-ensemble interpretation. The manifest of known states is
available in this control. A molecular analysis may also miss an unknown
state and cannot infer its occupancy from agreement among runs alone.

The [population sensitivity control](ensemble_linkage_sensitivity.md)
propagates a declared range of C's mass. It finds a change of direction
at 1/81 when A and B retain equal shares of the remaining population.

## Provider and credit

Reuse the existing [Motlagh and Hilser attribution](https://doi.org/10.1073/pnas.1120519109)
for ligand-dependent reweighting. The checks verify the criterion in the
complete and confined forecasts using Ackredit in the caller's session.
The enumeration and the constructed fractions supply no data citation.

The original [LandscapeMT handoff](ensemble_linkage.md#landscapemt-handoff)
was retried on 30 December 2026 from local source `3807806` on CPython
3.14.10. Importing the public estimator stopped at the missing `_rust`
extension. This case enumerates state draws from a declared distribution.
A live check of basin populations, temporal diagnostics and uncertainty
remains with
[LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7#issuecomment-22990).
