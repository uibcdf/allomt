# When does a change in exchange leave the population fixed?

A modulator can speed up both directions of a conformational transition
by the same factor. At equilibrium the two populations look unchanged.
After a perturbation they return to equilibrium faster. Use
`compare_two_state_exchange` to ask which of these two effects a pair
of [directed rate comparisons](state_kinetics.md) supports.

## Try the kinetic control

Use rates in `1/s`. A and B must be mutually exclusive and exhaustive.
Here the exact rates of the [K control](METHOD_AUDIT.md#five-controls)
have zero-width bounds. Both directions use the same reference, treated
condition and definitions of A and B.

```python
from math import isclose, log

from allomt import (
    StateKineticContext,
    StateKineticEstimate,
    StatePopulationContext,
    ThermodynamicQuantity,
    compare_state_kinetics,
    compare_two_state_exchange,
)

A = StatePopulationContext("receptor", "A", "x < 0", "fixed buffer")
B = StatePopulationContext("receptor", "B", "x >= 0", "fixed buffer")


def transition(origin, destination, before, after):
    context = StateKineticContext(origin, "transition_rate", "jump rate", destination)
    return compare_state_kinetics(
        context,
        modulator="M",
        observations=[
            StateKineticEstimate(
                context, ligand, ThermodynamicQuantity(k, "1/s", (k, k)), "control K"
            )
            for ligand, k in [(None, before), ("M", after)]
        ],
    )


result = compare_two_state_exchange(transition(A, B, 1, 4), transition(B, A, 3, 12))
assert result.pattern == "relaxation_only"
assert result.population.change.value == 0
assert result.reference.relaxation_time.value == 0.25
assert result.treated.relaxation_time.value == 0.0625

delay = ThermodynamicQuantity(log(2) / 4, "s")
early = result.compare_at_time(initial_population=0, delay=delay)
assert isclose(early.change.value, 7 / 64)
```

Starting entirely in A, after 173.29 ms the reference has 12.5% in B
and the treated condition has 23.4375%. The difference is **+10.9375
percentage points**. Starting entirely in B gives **−32.8125 points**
at the same time. Starting at the common stationary fraction of 25%
gives zero difference throughout. An equilibrium observation alone
misses the speed change. A single early measurement also cannot
identify its cause without the preparation and a model.

## Model and interpretation

For a closed, time-homogeneous two-state Markov process let `a` be the
rate A → B and `b` the rate B → A. If `x` is the fraction in B, entry
and exit give `dx/dt = a(1 − x) − bx`. The stationary solution and decay
of a displacement from it give the following quantities in each condition.

| Output | Calculation | Meaning |
| --- | --- | --- |
| `stationary.estimate` | `p = a / (a + b)` | Stationary fraction in the forward destination |
| `exchange_rate` | `a + b` | Decay rate in 1/s |
| `relaxation_time` | `τ = 1 / (a + b)` | Time in seconds for a displacement to fall to 1/e of its starting value |
| `compare_at_time(...)` | `x(t) = p + (x₀ − p) exp(−t/τ)` | Compared fractions after the same initial B fraction and delay |

The mean duration of a visit to B is `1/b` in this model. A measured
dwell time and the relaxation of the whole population answer different
questions. See the [reversible first-order relaxation derivation](https://chem.libretexts.org/Bookshelves/Physical_and_Theoretical_Chemistry_Textbook_Maps/Physical_Chemistry_%28LibreTexts%29/28%3A_Chemical_Kinetics_I_-_Rate_Laws/28.06%3A_The_Rate_Constants_of_a_Reversible_Reaction_Can_Be_Determined_Using_Relaxation_Techniques).

Match the full state definitions, target, conditions, probe, temperature
and modulator across directions. Check that the two rate definitions
describe the same process. AlloMT checks the structured contexts and
preserves the source and derivation of each estimate. Convert units with
PyUnitWizard before creating quantities. Both rates and any lower bounds
must be strictly positive. A zero rate may require an absorbing-state
model. The operation assumes fixed rates from time zero, with no other
states or changes in exposure. LandscapeMT owns fitting and assessment
of kinetic models from time series.

## Resolve only what the inputs support

`population.change` and `relaxation_time_change` are treated minus
reference. A negative time change means faster relaxation. The
population comparison at a fixed nonnegative delay records the common
starting fraction and time in its context.

Supply jointly enclosing rate bounds when available. For B, use the
low entry and high exit rates for the minimum, and the opposite corner
for the maximum. This also holds at finite time because, for every
`x` between zero and one, increasing `a` raises the derivative and
increasing `b` lowers it. The rate sum uses both lower or both upper
bounds. Taking its reciprocal reverses the order. Subtract the opposite
endpoints across conditions. A rectangle may be conservative when rates
are dependent. Separate marginal error bars do not guarantee joint coverage.

Choose `population_margin` in fractions and `relaxation_time_margin` as
a fixed quantity in seconds. Both default to zero. For measured inputs,
choose meaningful margins before comparing. An interval must be wholly
inside the inclusive margin or wholly beyond one side. Read
`population.direction` and `relaxation_time_direction` separately.

- `population_only`, `relaxation_only`, `both` and `within_margins`
  require both comparisons to resolve. “Only” is relative to the margins.
- `unresolved` preserves available point estimates if bounds are absent or
  straddle a decision boundary. One direction can still be informative.
- `missing_rates` retains a complete condition and both supplied comparisons.
  A missing direction prevents calculation for the affected condition.

The [credit record](scientific_credit.md) follows the comparison and each
finite-time prediction. The two Gilburt papers appear as data sources only
when their estimates are supplied.

## Offline checks

Run the [example](../examples/compare_two_state_exchange.py) from the
checkout. Omit `--aurora` for the analytical controls alone.

```bash
PYTHONPATH=src python -B -S examples/compare_two_state_exchange.py --aurora
```

The reference has rates (1, 3) per second. All rows start in A and use
the delay above. Changes in B are fractions.

| Case | Treated rates | Stationary ΔB | Δτ in s | ΔB at delay | Pattern |
| --- | --- | ---: | ---: | ---: | --- |
| M, F, N | (1, 3) | 0 | 0 | 0 | `within_margins` |
| P | (3, 1) | +0.5 | 0 | +0.25 | `population_only` |
| K | (4, 12) | 0 | −0.1875 | +0.109375 | `relaxation_only` |
| Mixed | (6, 2) | +0.5 | −0.125 | +0.4375 | `both` |
| Incomplete | (4, missing) | — | — | — | `missing_rates` |

The [Aurora A record](validation/aurora_a_kinetic_execution.json) gives
entry and exit rates of (2.1, 2.4) and (2.3, 0.7) per second for the
unphosphorylated and phosphorylated preparations. They imply active-loop
fractions of 0.467 and 0.767, close to the reported 0.46 and 0.77, and
relaxation times of 0.222 and 0.333 s. Under the recorded sensitivity
ranges, ΔB spans +0.200 to +0.399 and Δτ spans +0.056 to +0.176 s.
The original exit rates use equilibrium information. Agreement checks
consistency with the rounded inputs and cannot independently validate the
model or the relaxation times. See [the measurement and error conventions](state_kinetics.md)
and the studies by Gilburt and colleagues in [2017](https://doi.org/10.1002/anie.201704654)
and [2019](https://doi.org/10.1039/C8SC03669A).

The [tests](../tests/test_two_state_exchange.py) also compute probabilities
by summing the probabilities of discrete jumps over Poisson event counts.
These analytical checks leave molecular time resolution, hidden states,
sampling quality and functional consequences open.
