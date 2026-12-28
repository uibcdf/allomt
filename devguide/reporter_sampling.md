# How much can a reporter comparison resolve?

[AlloMT #62](https://git.uibcdf.org/MolI/allomt/issues/62) checks three
different limits on the [reporter comparison](reporter_dependence.md).
A bias in estimated bits, missing conformations and limited resolution
of a paired test each call for a different response.

## Reproduce

From the checkout, run the [analytical study](../examples/check_reporter_sampling.py).
The first command needs only the standard library. The second repeats the
study in an Ackredit session and exports the bibliography.

```bash
PYTHONPATH=src python -B -S examples/check_reporter_sampling.py
PYTHONPATH=src python -B examples/check_reporter_sampling.py --bibtex
```

The JSON reports moments, probabilities and rejection counts. It retains
one original attribution record and the number of comparisons for each
combination of references and recording status. [Credit](scientific_credit.md)
covers information measures and, when executed, block permutations.
The sampling distributions below are constructed controls. All tables,
supports and orientations are integrated with their probabilities. There
is no random seed or fitted trajectory.

## Bias from sparse states

Take two independent fair binary reporters X and Y in a given state Z.
Their true mutual information is zero. For n draws, enumerate every table
of counts a, b, c, d for 00, 01, 10, 11 with sum n. Each has probability
`n! / (a! b! c! d! 4ⁿ)`. Evaluate the empirical information in AlloMT for
each table and weight its first two moments by this probability.

| Independent observations in the state | Tables | Expected bits | Standard deviation in bits |
| ---: | ---: | ---: | ---: |
| 4 | 35 | 0.237288 | 0.266189 |
| 8 | 165 | 0.123598 | 0.154582 |
| 16 | 969 | 0.051969 | 0.074519 |
| 28 | 4495 | 0.027472 | 0.039109 |

Now fix the sample counts in two states in each of two independent arms.
The change in dependence is still zero in the population. Combine means
using the signed weights of each contrast. Independence lets us add
variances multiplied by the squared weights. The standard deviations
describe variation across independent repetitions of each design.

| Counts in reference → treated | Raw mean change ± SD in bits | Common-weight mean change ± SD in bits |
| --- | ---: | ---: |
| (16, 16) → (28, 4) | +0.001729 ± 0.071096 | +0.041070 ± 0.103969 |
| (16, 4) → (16, 4) | 0 ± 0.113033 | 0 ± 0.113033 |

In the first row the second state receives weight 10/32 in both arms.
Four treated observations give a larger expected estimate than 16 in
the reference. Common weights remove differences in the averaging
weights while retaining this estimation bias. The second design gives
both arms the smaller count in each state. The expected difference
vanishes here, at the cost of precision and a change of state weights.
Report counts and check sensitivity. Neither row provides a correction
for unknown reporter probabilities or correlated observations.

## Missing the same state twice

Fix 16 frames per arm. State one has probability 1/8. Each independent
block starts at equilibrium. At every subsequent frame, keep the previous
state with probability ρ and otherwise redraw from equilibrium. At ρ = 1
a block stays trapped throughout. A new file cut from one trajectory
does not give another independent equilibrium start.

For B blocks of length L, a state with probability p occupies all frames
in one arm with probability `[p (ρ + (1−ρ)p)^(L−1)]^B`. This gives three
possible sets of observed labels per arm. The study sends a representative
of each pair of sets to AlloMT with `required_driver_states=(0, 1)` and
weights the returned coverage category using independent arm probabilities.

| Persistence ρ | Blocks × length per arm | Both states in both arms | Same state missing in both | Different observed sets |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 × 16 | 77.78% | 1.39% | 20.83% |
| 0.9 | 1 × 16 | 5.94% | 52.60% | 41.46% |
| 0.9 | 4 × 4 | 24.59% | 25.41% | 50.00% |
| 1 | 1 × 16 | 0% | 78.125% | 21.875% |
| 1 | 4 × 4 | 17.10% | 34.36% | 48.53% |

With 16 independent starts of one frame the three probabilities equal
the first row for any ρ. [Declare the states](reporter_dependence.md#declare-required-states)
needed for interpretation before observing the samples. Without this
declaration, the middle outcome can pass an observed-support check.
Even complete coverage can leave very sparse states.

## What an exact paired test can detect

Each independent pair contains one block with all four X,Y combinations
in each Z state and one block with Y equal to X in state zero and reversed
in state one. Each block has eight frames. The reversal goes to treatment
with probability q and to the reference otherwise. The null q = 1/2 makes
the two labels exchangeable within each pair. The paired statistic is the
absolute change in raw conditional information. Marginal information
is zero in both arms throughout this control.

For n pairs with k reversals assigned to treatment, run all 2ⁿ swaps and
reject at an inclusive two-sided p-value of 0.05 or below. Sum the
binomial probabilities of the rejected k values. When q = 0.75 the two
arms have mismatch probabilities 1/8 and 3/8 after accounting for the
reversal in state one. The population change is 0.411 bits, the difference
of their binary entropies. When q = 1 the change is one bit.

| Pairs | Smallest p | Rejected k | False positives | Power at q = 0.75 | Power at q = 1 |
| ---: | ---: | --- | ---: | ---: | ---: |
| 3 | 0.25 | None | 0% | 0% | 0% |
| 5 | 0.0625 | None | 0% | 0% | 0% |
| 6 | 0.03125 | 0, 6 | 3.13% | 17.82% | 100% |
| 8 | 0.0078125 | 0, 8 | 0.78% | 10.01% | 100% |
| 10 | 0.001953125 | 0, 1, 9, 10 | 2.15% | 24.41% | 100% |

The identity and the complete swap always tie. Thus `2 / 2ⁿ` is a lower
bound for this paired p-value. Six independent pairs first permit a
rejection at 5%. Additional ties can still prevent rejection. The
discrete test can lose power between six and eight pairs because a
single reversal against the prevailing direction still prevents rejection
at eight. Ten pairs permit one such exception. Choose replicate counts
against plausible effect distributions and the intended test.

Repeating each frame twice in three pairs preserves the 0.25 minimum.
Deliberately assigning each duplicate pair a fresh ID instead gives six
apparent pairs. All three true orientations agree in 2 of 8 equally
probable null assignments, giving **25% false positives**. Preserve
independent pair identities. The software cannot infer them from labels.

## Scope

The three experiments have different sampling laws. The paired test here
does not test the common-weight contrast or establish that frames from
different molecular conditions are exchangeable. The numerical limits
do not transfer to other effects, tests or state models without a new
calculation. [Regression checks](../tests/test_reporter_sampling.py)
use entropy identities, short-path enumeration and exact orientation counts.
