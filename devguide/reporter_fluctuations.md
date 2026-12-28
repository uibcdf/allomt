# Why did a remote reporter become more variable?

[AlloMT #56](https://git.uibcdf.org/MolI/allomt/issues/56) ·
[Implementation](../src/allomt/reporter_fluctuations.py) ·
[Analytical controls](../examples/compare_reporter_fluctuations.py) ·
[Tests](../tests/test_reporter_fluctuations.py)

A modulator can change a reporter's variance while its mean stays fixed.
A broader distribution can reflect larger fluctuations within a state,
more frequent visits to a broad state or greater separation of state
means. A change in one component can also cancel a change in another.

`decompose_reporter_fluctuations` measures these contributions given
a common partition into states. The [CAP dynamics study](https://pubmed.ncbi.nlm.nih.gov/16906160/)
motivates looking beyond mean changes. This implementation has been
checked on analytical examples. It has no measured accuracy on CAP or
other molecular systems.

## Use matched observations

Use a single, dimensionless reporter. Examples include a projection
divided by a fixed length or a distance divided by its reference scale.
Record the atom mapping, observable, alignment, transformation and
scale in `reporter` and the evidence source in `provenance`. Centering or
standardizing each condition separately could erase the signal.

For each condition and state, supply a [state population](state_populations.md)
and the corresponding conditional mean and **population variance** of
the reporter. Use the same sampling weights for all three quantities.
For an empirical distribution of equally weighted observations, use the
mean squared deviation with divisor n. A standard deviation, a standard
error of the mean and a variance are different inputs.

```python
import allomt as amt

a = amt.StatePopulationContext("receptor", "A", "x < 0", "fixed buffer")
b = amt.StatePopulationContext("receptor", "B", "x >= 0", "fixed buffer")


def observation(state, ligand, fraction, center, variance):
    population = amt.StatePopulation(
        state,
        ligand,
        amt.ThermodynamicQuantity(fraction, "dimensionless"),
        "exact model",
    )
    return amt.StateReporterMoments(
        population, "remote displacement / fixed length", center, variance, "model"
    )


result = amt.decompose_reporter_fluctuations(
    modulator="M",
    observations=[
        observation(a, None, 0.75, 0, 1),
        observation(b, None, 0.25, 2, 1),
        observation(a, "M", 0.25, 0, 1),
        observation(b, "M", 0.75, 4, 5),
    ],
)
assert result.reference.variance == result.reweighted_reference.variance == 1.75
assert result.treated.variance == 7
assert result.variance_change == 5.25
assert result.population_contribution == 1
assert result.within_state_contribution == 2
assert result.state_mean_contribution == 2.25
```

The example changes several quantities at once. Switching populations first
leaves the variance at 1.75. Switching populations after changing the state
moments adds 2. Their average assigns 1 to population redistribution.
This distinction matters when the modulator also changes the fluctuations
within each state.

## Calculation

Let p and q be the reference and treated fractions. Let m and v be
the state means and conditional variances at reference, with n and w
their treated counterparts. For a set of fractions p, use the law of total
variance.

```text
mean(p,m) = Σᵢ pᵢ mᵢ
W(p,v)    = Σᵢ pᵢ vᵢ
B(p,m)    = Σᵢ pᵢ (mᵢ − mean(p,m))²
V(p,m,v)  = W(p,v) + B(p,m)
```

`reweighted_reference` uses V(q,m,v). It answers what changing only
the fractions to the observed treated values would do to the reference
reporter. This requires a treated distribution. The
[ensemble forecast](ensemble_linkage.md) is a separate way to predict
fractions from state-specific association preferences.

The symmetric decomposition takes the average of changing populations
first and last. W depends only on populations and conditional variances.
B depends only on populations and state means. Consequently the following
split also equals the average over all six orders of changing the three
inputs.

```text
population   = [V(q,m,v) − V(p,m,v) + V(q,n,w) − V(p,n,w)] / 2
within state = [W(p,w)   − W(p,v)   + W(q,w)   − W(q,v)]   / 2
state means  = [B(p,n)   − B(p,m)   + B(q,n)   − B(q,m)]   / 2
sum          = V(q,n,w) − V(p,m,v)
```

This is the [Shapley value](https://doi.org/10.1515/9781400881970-018)
for a game whose value is the variance change after replacing a subset of
inputs. [Method credit](scientific_credit.md) identifies this specific rule.

The averaging rule shares interactions equally between the changing
inputs. Reversal changes the sign of each contribution. A uniform
translation can change the overall mean while preserving the variance.
Contributions can be negative and can exceed the total change in magnitude.
The choice of states affects their interpretation. This accounting does
not identify a causal mechanism, entropy change, transition rate or
functional effect.

## Coverage and numerical limits

- Use a null modulator for reference and the named modulator for treatment.
  Keep the target, shared conditions, fixed probe and temperature matched.
  A probe, if present, must be distinct from the modulator. Each unique
  state name must have the same definition in both conditions.
- The states must partition the entire ensemble and have positive support
  in both conditions. A missing or unsampled state prevents the matched
  comparison. Check upstream coverage, including unassigned mass. A list
  of fractions alone cannot reveal discarded frames.
- Each arm must sum to one within 1e−12. Normalize only this rounding
  tolerance. Supply finite point estimates with nonnegative variances.
  Nontrivial population intervals require joint draws to retain dependence
  between populations and moments. For each draw rerun the entire comparison.
- All results are dimensionless points. The operation retains the original
  observations and computes the changes before rounding the individual
  outputs. It uses rational arithmetic on the supplied floating-point
  inputs for small state sets. Results that overflow or underflow to zero
  raise an error. Use the reported changes directly at large offsets.

## Offline checks

```bash
PYTHONPATH=src python -B -S examples/compare_reporter_fluctuations.py
```

In the [original five controls](METHOD_AUDIT.md#five-controls) the
fluctuation reporter is independent of the state. Only F changes its
variance. The extra controls vary the relationship to the state.

| Case | Mean change | Variance before → after | Population | Within state | State means |
| --- | ---: | ---: | ---: | ---: | ---: |
| M, P, K, N | 0 | 1 → 1 | 0 | 0 | 0 |
| F | 0 | 1 → 4 | 0 | +3 | 0 |
| Redistribution | 0 | 1 → 4 | +3 | 0 | 0 |
| Separation | 0 | 1 → 4 | 0 | 0 | +3 |
| Cancellation | 0 | 4 → 4 | 0 | −3 | +3 |
| Mixed | +2.5 | 1.75 → 7 | +1 | +2 | +2.25 |

In redistribution, state B has variance 4.5 and state A has variance
0.5. Increasing B from 1/8 to 7/8 reproduces the same marginal moments
as F with both conditional variances fixed. In separation, equally
populated point states move from ±1 to ±2. The regression tests also
expand 27 artificial ensembles into individual samples and check all
729 ordered comparisons against the directly pooled variance.

## Paired block control

The example uses six constructed pairs with within-state contributions
1 through 6. For a null under which treatment labels are exchangeable
within independent pairs, reverse entire pairs, keeping all their states
together. Count assignments with an absolute sum at least as large as
the observed one. All 64 assignments are enumerated. Aligned changes
give 2/64. Reversing pairs 1, 3 and 6 gives 64/64. A separate check
with [SciPy's paired permutation test](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html)
reproduced both tails. The example needs only the standard library and AlloMT.

These fractions illustrate the behavior of the statistic on constructed
data. They provide no experimental significance. Real studies need
independent paired units, a justified exchangeability assumption and
sufficient coverage within each pair. Consecutive correlated frames
cannot be counted as independent experiments. Sampling quality and
measurement noise remain separate checks.
