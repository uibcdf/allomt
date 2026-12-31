# Predicting binding linkage from equilibrium populations

[AlloMT #55](https://git.uibcdf.org/MolI/allomt/issues/55) ·
[Implementation](../src/allomt/ensemble_linkage.py) ·
[Five controls](../examples/compare_mechanism_controls.py) ·
[Method selection](METHOD_AUDIT.md#first-forecast-and-independent-test)

**Can a modulator shift the population of a state without changing probe
affinity?** Yes. The same 25% to 75% shift of state B yields increased,
decreased or unchanged probe association in the example below. The
direction depends on which states the probe favors.

The [credit record](scientific_credit.md#which-references-appear) identifies
[Motlagh and Hilser](https://doi.org/10.1073/pnas.1120519109) for the use
of ligand-dependent ensemble weights.

## Working model

Consider two distinct binding sites at equilibrium. Fix the receptor
construct, conditions, temperature and standard state in a
`BindingCycleContext`. Define mutually exclusive, exhaustive states
that mean the same thing under each occupancy. Assume one ligand per site
and independent binding **within each state**. This isolates the part of
linkage that redistribution alone can explain. Use a different model if
occupation alters the other site's affinity within a state.

For each state supply the fraction p of the ensemble with both sites
vacant and relative association constants m and r for modulator and probe.
Here p denotes the state's share **among ligand-free receptors**.
The factors are dimensionless ratios on a common scale for each ligand.
A stronger binder has a larger factor. Dissociation constants would enter
inversely after conversion to ratios under matched conditions. Neither a
docking score nor a measured response is a relative association constant.

The four columns of statistical weights are p, p m, p r and p m r.
Normalizing each column gives a distribution conditional on occupancy.
The predicted probe association ratio is

```text
α = K_assoc(probe | modulator bound) / K_assoc(probe | modulator absent)
  = E_p[m r] / (E_p[m] E_p[r])
  = 1 + Cov_p(m, r) / (E_p[m] E_p[r]).
```

Thus α is reciprocal under ligand exchange. α > 1 favors binding, α < 1
opposes binding and α = 1 gives neutral binding linkage under the model.
The compatible [cycle convention](thermodynamic_coupling.md) is
ΔΔG = −RT ln α. Compare with an independently measured cycle. Reversing
the model labels serves as an algebra check only. A functional response,
dose dependence, time course or causal path requires additional evidence.

## Example

```python
import allomt as amt

context = amt.BindingCycleContext(
    "two-site receptor", "fixed buffer", amt.ThermodynamicQuantity(300, "K"), "1 mol/L"
)
result = amt.predict_ensemble_linkage(
    context,
    modulator="M",
    probe="R",
    states=[
        amt.EnsembleBindingState("A", "x < 0", 0.75, 1, 1, "analytical input"),
        amt.EnsembleBindingState("B", "x >= 0", 0.25, 9, 3, "analytical input"),
    ],
)
a, b = result.states
assert b.reference.population == 0.25
assert (b.modulator_only, b.probe_only, b.both) == (0.75, 0.5, 0.9)
assert result.association_ratio == 5 / 3
```

| Probe factors A, B | B with modulator only | α | Probe binding |
| --- | ---: | ---: | --- |
| 1, 3 | 0.75 | 5/3 | Stronger |
| 3, 1 | 0.75 | 3/5 | Weaker |
| 1, 1 | 0.75 | 1 | Unchanged |

The [four-state control](../tests/test_ensemble_linkage.py) also gives
α = 1 when both ligands favor particular states but their preferences
are independent across the ensemble.

Supply nonempty names, state definitions and provenance. Use unique state
names, strictly positive finite fractions summing to one within 1e−12
and strictly positive finite factors. A single occupied state is the
neutral limit. Treat unknown support, unassigned frames or a missing
preference as unresolved. Investigate the sampling or state model before
calling the forecast. A numerically complete vector alone cannot prove
coverage. The operation preserves inputs in order, normalizes small
roundoff in the prediction and uses exact rational products of the supplied
floating-point values for small ensembles. It rejects a positive output
that would round to zero or overflow. All new outputs are unitless point
predictions. The original context retains its fixed temperature in K.
No uncertainty interval or decision threshold is inferred.

## Reproduce the five controls

From a source checkout use only Python and the local package.

```bash
PYTHONPATH=src python -B -S examples/compare_mechanism_controls.py
```

The [baseline design](METHOD_AUDIT.md#five-controls) specifies the signals.
The output columns below are changes from the reference, except for α.
Each response and fluctuation is in reduced units.

| Case | Predicted ΔB | α | Observed ΔB | Remote response | Mean | Variance | Relaxation rate (1/s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| M | 0 | 1 | 0 | 1/3 | 0 | 0 | 0 |
| P | 1/2 | 5/3 | 1/2 | 0 | 0 | 0 | 0 |
| F | 0 | 1 | 0 | 0 | 0 | 3 | 0 |
| K | 0 | 1 | 0 | 0 | 0 | 0 | 12 |
| N | 0 | 1 | 0 | 0 | 0 | 0 | 0 |

Only ΔB and α are model predictions. Mechanical displacement is supplied
analytically. Mean and variance summarize a symmetric two-point reporter.
[Rate comparisons](state_kinetics.md) use both directions. For this
two-state process the relaxation rate is their sum and the stationary B
fraction is the forward rate divided by that sum. P swaps rates (1, 3)
to (3, 1) per second. K scales both by four. The
[population comparison](state_populations.md) uses those stationary
fractions independently of the forecast. The [tests](../tests/test_mechanism_controls.py)
change the observation while keeping the prediction fixed. These
constructed controls verify arithmetic and scope. They cannot establish
predictive accuracy on an unseen molecule.

## LandscapeMT handoff

The [three-state sampling control](linkage_sampling.md) quantifies
the effect of missing a state on the association ratio. It uses
known occupancies and fixed binding preferences.
For a supplied population range, [bound the association ratio](ensemble_linkage_sensitivity.md)
over all mixtures of two complete population vectors.

With a built LandscapeMT, run the optional check in a separate process.

```bash
PYTHONPATH=src python -B examples/compare_mechanism_controls.py --landscapemt
```

The [joint check](METHOD_AUDIT.md#providers-and-a-first-landscapemt-check)
uses four coordinates, original frame IDs 5, 7, 11 and 17, fixed basins
[−2, 0) and [0, 2), and known occupancy weights. It checks assignments,
both populations, the weighted forecast and a missing quarter of the
mass. The weights encode the same analytical hypothesis. This checks
interoperability, independently of experimental validation.

**Receiving status.** The standalone example ran on Python 3.14.10.
The optional run from LandscapeMT source `3807806` stopped before the
estimator because its native extension was absent. No substitute
estimator was used. [LandscapeMT #1](https://git.uibcdf.org/MolI/landscapemt/issues/1)
is the coordination route. After successful receiving, test joint
population uncertainty and incomplete sampling on a known landscape
before a [molecular study](simulation_budget.md#decision-before-spending-more).
