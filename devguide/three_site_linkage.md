# Does occupying C change the coupling between A and B?

[AlloMT #75](https://git.uibcdf.org/MolI/allomt/issues/75) ·
[Implementation](../src/allomt/three_site_linkage.py) ·
[Seven controls](../examples/compare_three_site_linkage.py) ·
[Tests](../tests/test_three_site_linkage.py) ·
[Credit](scientific_credit.md#which-references-appear)

Yes in the reversal control. When C is vacant, occupying A doubles
the association constant at B. When C is occupied, occupying A halves
that constant. We can measure this change even when we have no
[residue pathway](communication_routes.md) for it.

## A prediction with one state withheld

Use three distinguishable sites. Each site can be empty or singly
occupied. The labels identify sites even if all three bind the same
species. A single [binding context](thermodynamic_coupling.md) fixes the
target, temperature, standard state and conditions including activities.
Supply the dimensionless statistical weight of each exact occupancy
pattern. For example, `("A", "C")` means A and C occupied **and B vacant**.
The empty tuple means all three sites vacant.

Use `predict_pairwise_triple_weight` with seven weights. It requires the
triple to be absent. Use an external scale such as the all-vacant
reference. Normalizing by a total containing the held-out state leaks
information about it. The predicted weight is on the same scale as the
input and may exceed one. Use `assess_three_site_linkage` with all eight
weights to measure the departure from that prediction.

```python
import allomt

context = allomt.BindingCycleContext(
    "synthetic receptor",
    "fixed activities",
    allomt.ThermodynamicQuantity(300, "K"),
    "1 mol/L",
)
options = dict(sites=("A", "B", "C"), provenance="analytical reversal control")
weights = {
    (): 1,
    ("A",): 2,
    ("B",): 3,
    ("C",): 4,
    ("A", "B"): 12,
    ("A", "C"): 4,
    ("B", "C"): 9,
}
prediction = allomt.predict_pairwise_triple_weight(context, weights=weights, **options)
assert prediction.predicted_weight == 18

full = weights | {("A", "B", "C"): 4.5}
result = allomt.assess_three_site_linkage(context, weights=full, **options)
ab = result.pairs[0]
assert ab.pair == ("A", "B") and ab.third_site == "C"
assert (ab.when_vacant, ab.when_occupied) == (2, 0.5)
assert result.three_site_factor == 0.25
assert result.coupling_change.unit == "kJ/mol"
assert round(result.coupling_change.value, 5) == 3.45789
```

The caller checks common preparation, equilibrium, site identity and
coverage. Weights must be positive and finite. A missing state, a
physically forbidden occupancy and an observed zero count need separate
treatment upstream. These operations reject them. They add no pseudocounts.
Pattern order is immaterial. Repeated sites, unknown labels and reversed
duplicates are invalid. Results keep a detached tuple of pattern and
weight pairs in the declared site order, the context and provenance.

## What is measured

Let W denote the supplied weights. In a pairwise model the three
single-site factors and three pair interactions determine triple
occupancy. Applying the [microstate factorization of Kaihnsa et al.](https://doi.org/10.1007/s00285-020-01540-8)
to weights relative to W(∅) gives the following prediction and factor.

```text
predicted W(ABC) = W(∅) W(AB) W(AC) W(BC) / [W(A) W(B) W(C)]
κ = W(ABC) / predicted W(ABC)
```

Following the [four-state linkage convention](https://doi.org/10.1016/j.tibs.2008.05.009),
the association ratio for a pair is the fold change in association
at either site when the other binds. For the pair AB the two faces
of the occupancy cube give

```text
α(AB | C vacant)   = W(AB) W(∅)  / [W(A)  W(B)]
α(AB | C occupied) = W(ABC) W(C) / [W(AC) W(BC)]
κ = α(AB | C occupied) / α(AB | C vacant)
change in coupling free energy = −RT ln κ
```

Each α above one favors association, while a value below one opposes
it. κ compares the two α values. When κ equals one the coupling stays
constant, even if the two sites interact strongly. For κ above one,
association becomes relatively more favorable. It can still remain
unfavorable. The same quotient holds for AC and BC by cancellation.
All three use the same weights, so agreement checks algebra only.

Changing the overall normalization or multiplying every pattern by
one activity factor per occupied site preserves the linkage ratios.
Products of the supplied floating-point values use exact fractions
before conversion of the ratios. Predictions and positive ratios outside
the representable range raise an error. Use fixed K for temperature.
The change uses the existing [gas constant and energy convention](thermodynamic_coupling.md#input-and-result-contract)
and retains kJ/mol even under an application policy set to kcal/mol.
The estimates have no uncertainty bounds or significance classification.

## Test cases

The [example](../examples/compare_three_site_linkage.py) uses 300 K
and W(∅) = 1 throughout. The first three rows hold all seven weights
in the worked example fixed. Only W(ABC) changes.

| Model | Predicted ABC | Supplied ABC | α for AB with C vacant | α for AB with C occupied | κ | Change in kJ/mol |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairwise | 18 | 18 | 2 | 2 | 1 | 0 |
| Enhanced | 18 | 72 | 2 | 8 | 4 | −3.45789 |
| Reversed AB | 18 | 4.5 | 2 | 0.5 | 0.25 | +3.45789 |
| Independent | 1 | 1 | 1 | 1 | 1 | 0 |
| Triple only | 1 | 4 | 1 | 4 | 4 | −3.45789 |
| Same totals | 0.75 | 1 | 0.5 | 2/3 | 4/3 | −0.71758 |
| Mixture | 15.625 | 14 | 1.25 | 1.12 | 0.896 | +0.27392 |

**Unresolved sites.** Start with unit weights. In the triple-only
case change just W(ABC). In the same-totals case change only W(AB)
to 0.5 and W(BC) to 1.5. Both the independent and same-totals models
have summed weights 1, 3, 3 and 1 for zero through three occupied sites.
Even a complete titration varying a common activity would leave these
two models indistinguishable by total occupancy. The different κ values
require information resolving individual patterns.

**A hidden conformation.** Two conformations have equal ligand-free
weights. Within each conformation binding is independent, with factors
of 1 at each site in the first and 3 in the second. Summing over
conformations gives W = (1 + 3ⁿ)/2 for any pattern of size n. Occupying
C raises the second conformation's share from 1/2 to 3/4 when A and B
are vacant. The [two-site ensemble calculation](ensemble_linkage.md)
reproduces both conditional ratios. The non-unit κ can arise entirely
from redistribution. It does not establish direct three-body forces.

The tests also check all six site permutations, changes of scale by
10⁻²⁵⁰ and 10²⁵⁰, the energy difference between two separately specified
reciprocal binding cycles, incompatible inputs and branch-specific credit.

## Reproduce

From the repository root the first command needs only Python. The second
adds Ackredit. The optional unit-policy test uses PyUnitWizard.

```bash
PYTHONPATH=src python -B -S examples/compare_three_site_linkage.py
PYTHONPATH=src python -B examples/compare_three_site_linkage.py --bibtex
python -B -m pytest --receptor=llm tests/test_three_site_linkage.py tests/test_thermodynamic_coupling.py tests/test_ensemble_linkage.py
```

For a molecular test, reserve an independently measured triple pattern
or conditional cycle, retain replicate identities and obtain joint
uncertainty on the weights. The controls establish analytical behavior.
They do not qualify a forecast on a protein or identify a causal route.
