# Allosteric changes in conformational kinetics

Use this P03 operation to compare a supplied transition rate or mean state
dwell time across an intervention. A transition rate refers to an ordered pair
of receptor conformations. A mean dwell time describes a visit to one
conformation until its next exit. General kinetic estimation from trajectories
is coordinated with LandscapeMT. BindingMT owns kinetics of ligand binding.
[P03 objective](PROPOSED_EXTENSIONS.md#p03--quantitative-energetic-and-kinetic-coupling) ·
[Component responsibilities](COMPONENT_RESPONSIBILITIES.md#accepted-p01p10-with-shared-responsibilities)

When both directions of a reversible transition are available, use
[the two-state comparison](two_state_exchange.md) to check whether
the stationary fraction, the relaxation time or both change. Preserve
any dependence on equilibrium data in the rate derivations.

## Kinetic comparison

Declare the construct, comparable conditions and state definitions using
`StatePopulationContext`. Use a `StateKineticContext` with `transition_rate`
and a destination state, or `mean_dwell_time` and the state whose visits are
observed. Its definition identifies the compared kinetic quantity and relevant
method assumptions. Supply finite positive dwell means or nonnegative rates,
with their original source and derivation. Use `s` and `1/s` respectively.
Convert units at the boundary with PyUnitWizard.

```python
from allomt import (
    StateKineticContext,
    StateKineticEstimate,
    StatePopulationContext,
    ThermodynamicQuantity,
    compare_state_kinetics,
)

active = StatePopulationContext(
    target="declared receptor construct",
    state="active",
    state_definition="active conformation assigned by one measured state reporter",
    conditions="matched receptor preparation and observation protocol",
)
context = StateKineticContext(
    active, "mean_dwell_time", "mean duration of a visit until exiting the state"
)
reference = StateKineticEstimate(
    context,
    None,
    ThermodynamicQuantity(0.50, "s", (0.40, 0.60)),
    "reference time-series estimate",
)
treated = StateKineticEstimate(
    context,
    "modulator",
    ThermodynamicQuantity(1.25, "s", (1.00, 1.50)),
    "treated time-series estimate at the declared exposure",
)
shift = compare_state_kinetics(
    context, modulator="modulator", observations=(reference, treated)
)
```

The signed difference is treated minus reference. Bounds propagate by
interval subtraction and retain the caller's uncertainty interpretation.
Direction requires the entire interval to fall on one side of the fixed
neutral margin or within it. Supply that margin in the endpoint unit. A
missing estimate preserves the available observation. A point-only
difference remains unresolved. A zero rate is a valid supplied point and
uses the same signed difference.

## Connect kinetics to a design question

Pass the report from `assemble_conformational_design_evidence` and any
`StateKineticShift` results to `attach_state_kinetics`. A dwell estimate
matches the specified design state. A rate matches at either endpoint and
retains the directed transition. Both require matched construct, conditions,
probe, intervention and state definition. Known temperatures must agree.
Evidence with a missing contrast or one unavailable temperature is
incomplete when the other fields match.

The resulting kinetic entries preserve the comparisons and compatibility
statuses alongside the original design report. Use the derivation and source
fields to identify how a rate, dwell time or population depends on other
measurements. A compatible context establishes where the quantities can be
interpreted together. [Population and design evidence](state_populations.md#design-evidence)

## Published Aurora A example

The source replay uses the two apo preparations compared by Gilburt et al.
with the same human Aurora A K224C/S283C TMR reporter. It treats activation-loop
phosphorylation as the intervention. The population comparison uses Table 1
of the 2019 paper. The phosphorylated entry fit uses the error of 0.2/s
from the original 2017 report. The 2019 comparison quotes 0.1/s for that
error. [2019 comparison](https://doi.org/10.1039/C8SC03669A) ·
[Original phosphorylated fit](https://doi.org/10.1002/anie.201704654) ·
[Pinned replay protocol](validation/aurora_a_kinetic_protocol.json)

| Quantity | Unphosphorylated apo | Phosphorylated apo | Change | Sensitivity range |
| --- | ---: | ---: | ---: | ---: |
| Population of the active loop | 46% | 77% | +31 percentage points | [+28, +34] percentage points |
| Rate of entry into the active loop | 2.1/s | 2.3/s | +0.2/s | [−0.1, +0.5]/s |
| Rate of exit from the active loop | 2.4/s | 0.7/s | −1.7/s | [−2.1, −1.3]/s |
| Mean dwell in the active loop | 0.4 s | 1.5 s | +1.1 s | [+0.5, +1.7] s |

The sensitivity ranges use the reported errors. The entry-rate change is
unresolved at zero margin. The source derives the exit rates using the entry
fits and population equilibrium constant, then expresses active-state
residence from the exit rates. The replay retains these dependencies in the
observations. The three kinetic comparisons match the active-loop design
context. [Published kinetic comparison](https://pubs.rsc.org/en/content/articlepdf/2019/sc/c8sc03669a#page=2)

With AlloMT and PyUnitWizard available, reproduce the results from the
versioned estimates.

```bash
python examples/replay_aurora_a_state_kinetics.py /path/to/new-report.json
```

The source replay on Linux with Python 3.14 reproduced the four contrasts
and their sensitivity ranges. It produced identical bytes under an alternate
session unit policy. The receipt identifies the input and output digests and
the 59 focused tests. [Execution evidence](validation/aurora_a_kinetic_execution.json)
