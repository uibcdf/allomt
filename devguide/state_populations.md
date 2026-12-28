# Allosteric shifts in conformational populations

Use a population comparison to assess whether a modulator favors a state of
interest under specified conditions. AlloMT compares supplied estimates and
connects their allosteric interpretation to evidence for affinity and function.
General state estimation, free-energy landscapes and transition kinetics are
coordinated with LandscapeMT. [P03 objective](PROPOSED_EXTENSIONS.md#p03--quantitative-energetic-and-kinetic-coupling) ·
[Component responsibilities](COMPONENT_RESPONSIBILITIES.md#accepted-p01p10-with-shared-responsibilities)

The [ensemble model](ensemble_linkage.md) predicts conditional fractions
from the reference distribution and binding preferences. The comparison
below takes observations at both conditions.

For a reporter measured within each state, the
[fluctuation comparison](reporter_fluctuations.md) uses both sets of
fractions to separate redistribution from changes in conditional moments.

## Population comparison

Declare the receptor construct, state and population definition, shared
conditions and fixed probe. The state definition specifies which ensemble the
fraction refers to and how it was assigned. Use a null probe for a probe-free
comparison. Supply the reference and treated estimates in dimensionless
fraction units on the same scale. Record exposure, measurement or estimator,
and the source of the bounds in each estimate's provenance.

```python
from allomt import (
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    compare_state_populations,
)

context = StatePopulationContext(
    target="matched receptor construct",
    state="preferred state",
    state_definition="assigned fraction of the declared equilibrium population",
    conditions="matched preparation, temperature and ligand exposure protocol",
)
reference = StatePopulation(
    context,
    None,
    ThermodynamicQuantity(0.25, "dimensionless", (0.20, 0.30)),
    "supplied reference estimate and bounds",
)
treated = StatePopulation(
    context,
    "modulator",
    ThermodynamicQuantity(0.50, "dimensionless", (0.45, 0.55)),
    "supplied treated estimate and bounds at the declared exposure",
)
shift = compare_state_populations(
    context, modulator="modulator", observations=(reference, treated)
)
```

The signed result is treated minus reference. A difference of 0.25 is an
increase of 25 percentage points. The two input bounds should jointly enclose
the estimates for the caller's uncertainty interpretation. Interval
subtraction propagates their enclosing rectangle. The default neutral margin
is zero. With an explicit margin in fraction units, the entire difference
range must fall beyond the margin for a directional claim, or within it for
`within_margin`. An overlap or point-only estimate gives `unresolved`. A
missing estimate yields `missing_conditions` and retains any available input.

Supply each state directly. This contract preserves the reported population
of the named state, including when other states are unreported or separately
fitted. Convert other units with explicit PyUnitWizard targets at the input
boundary.

## Design evidence

Pass the population comparison and any existing `ThermodynamicCoupling` and
`FunctionalModulation` or `PairedFunctionalModulation` results to
`assemble_conformational_design_evidence`. Use shared identifiers for the
target construct, conditions, fixed probe and modulator when the underlying
experiments or models support that correspondence. The declared conditions
cover the relevant biochemical background and comparable exposures across
readouts. An affinity match also checks the absolute temperature in K.

| Match | Evidence recorded |
| --- | --- |
| `compatible` | Shared context and a probe binding contrast or four-arm functional modulation, respectively. Each input retains its uncertainty decision. |
| `incompatible` | Supplied estimate with conflicting identifiers. The report lists the mismatched fields. |
| `incomplete` | Matching available identifiers with a required temperature or contrast missing. The report lists the missing fields. |
| `missing` | The affinity or functional report was absent. |

The result keeps the source records, even when a channel is incompatible or
incomplete. A match supports reading the population shift, affinity change
and functional modulation together in their own units and scientific contexts.
[Binding coupling](thermodynamic_coupling.md) ·
[Functional modulation](archive/first_scientific_workflow.md#assessing-probe-dependent-functional-modulation) ·
[Analytic controls](../tests/test_state_population.py)

## Published Aurora A example

The replay uses the apo and TPX2(1–43) entries for the unphosphorylated human
Aurora A K224C/S283C reporter from Table 1 of Gilburt, Girvan, Blagg, Ying and Dodson.
The active and inactive activation-loop fractions come from the published
single-molecule fluorescence fits. The active and inactive estimates sum to
98% in the apo condition and 102% with TPX2. The replay preserves the
individual fitted values and uses each reported fitting error as a descriptive
sensitivity input. [Primary source](https://doi.org/10.1039/C8SC03669A) ·
[Pinned replay protocol](validation/aurora_a_population_protocol.json)

| Loop state | Apo | With TPX2 | Change, percentage points | Sensitivity range, percentage points |
| --- | ---: | ---: | ---: | ---: |
| Active | 46% | 56% | +10 | [+4, +16] |
| Inactive | 52% | 46% | −6 | [−9, −3] |

For the active-loop design question, the report retains the separately
published Aurora A ADP/TPX2 affinity cycle with its original fitted-affinity
context. The different reporter construct, assay conditions and probe
declaration make the affinity link incompatible. The functional comparison is
missing. [Companion affinity evidence](thermodynamic_coupling.md#published-aurora-a-example-with-both-paths)

With AlloMT and PyUnitWizard available, run the example from the checkout.
It reads the versioned data summaries offline and writes a new JSON report.

```bash
python examples/replay_aurora_a_state_populations.py /path/to/new-report.json
```

The source replay on Linux with Python 3.14 reproduced both shifts, their
reported-fit sensitivity ranges and the compatibility outcomes. The report
was byte-identical with a different session unit policy. The receipt
identifies the executed commit, input and report digests, and 52 focused
tests. [Execution evidence](validation/aurora_a_population_execution.json)
