# Does the CARDS score depend on which trajectories are paired?

Two dihedrals may switch regimes at the same time in every run because
all runs follow a common schedule. The [CARDS](cards.md) DD score alone
cannot distinguish this from synchrony specific to each replicate.
`assess_cards_sampling` tests whether the observed pairing is unusual and
separately estimates how much a score varies when resampling replicates.

## Try the controls

The [example](../examples/check_cards_sampling.py) constructs two
dihedrals with one quiet interval of 64 steps and 64 rapid changes.
Run it from the checkout. The first command needs only Python. The second
exports the [scientific references](scientific_credit.md#cards-method-credit)
with Ackredit.

```bash
PYTHONPATH=src python -B -S examples/check_cards_sampling.py
PYTHONPATH=src python -B examples/check_cards_sampling.py --bibtex
```

Use `PYTHONPATH=src:examples` for the snippet. For measured data replace
`controls(...)` with one [CardsTrajectory](cards.md#try-the-method) per
independent replicate. Keep the original identifiers and frame indices.

```python
from check_cards_sampling import controls
from allomt import assess_cards_sampling

starts = (0, 8, 16, 24)
result = assess_cards_sampling(
    controls(starts, starts),
    first="A",
    second="B",
    term="dd",
    max_permutations=24,
    max_bootstrap_fits=35,
)
assert result.observed == 1 and result.pair.ss.normalized == 0
assert result.permutation.p_value == 1 / 24
assert result.bootstrap.draws == 256 and result.bootstrap.std == 0
```

Choose one pair and one term before examining results. `first` and
`second` set the orientation even if input columns change order.
Use `ss`, `sd`, `ds`, `dd`, `disorder_mediated` or `holistic` on
shared complete intervals, or `structural_all` on jointly assigned
rotamers. The observed score, means and standard deviations use
dimensionless normalized values. The two sums can exceed one.

## Two different resampling questions

Supply independent draws from the same protocol, with equal numbers
of frames and the same physical interval. Frame positions must refer
to the same elapsed times. The caller is responsible for independence
and alignment. Restarts or parts of the same realization cannot acquire
independence through new identifiers. The [saved peptide](cards.md#saved-pentalanine-replay)
provides one trajectory even with 5,000 frames.

**Permutation.** Request this [whole-block test](https://doi.org/10.1016/j.neuroimage.2015.05.092)
only if reassigning whole second-angle
traces across replicates preserves the joint distribution under the null.
A shared batch effect or matching by preparation can invalidate an
unrestricted exchange. AlloMT retains frame order, autocorrelation and the
rotamer and regime series together. Each trace occurs once, so the pooled
waiting times are invariant. Each pairing has its own overlap between
complete intervals. The algorithm pools the corresponding contingency
tables before calculating information.

The one-sided p-value counts scores at least as large as observed among
all `n!` permutations, including the identity and ties. The comparison
allows relative tolerance `1e-12` and absolute tolerance `1e-14`. A small
tail means that the matching matters under this null. A driver shared
within individual replicates can produce that result. No multiple-testing
correction or causal interpretation is supplied.

**Bootstrap.** The [CARDS authors](https://sukritsingh.github.io/thesis/mainch2.html)
resampled trajectories. Here [Efron's empirical bootstrap](https://doi.org/10.1214/aos/1176344552)
samples `n` paired trajectories with replacement. Every
draw refits persistence, exchange and the dynamical regimes using the
original core definitions and likelihood cutoff. Only the per-trace core
visits and transition locations can be reused. The multiplicities
`m₁, …, mₙ` determine the result, so AlloMT evaluates each multiset once
and weights it by `n! / ∏ mᵢ!`. For six trajectories 462 fits represent
46,656 equally likely ordered draws. The standard deviation uses the
whole empirical distribution with divisor `nⁿ`. It estimates sampling
spread. A small spread can reflect unobserved variability, especially
with few replicates or near classification thresholds. The calculation
provides neither a confidence interval nor a test of equilibrium.

## Coverage and computation limits

Both budgets default to zero. Each method either fits in its own
budget or skips enumeration. The permutation requires `n!` evaluations
and caches tables for `n²` pairings. The bootstrap requires
`C(2n−1,n)` evaluations. Choose budgets for small studies with these
costs in mind. Each bootstrap fit still processes all sampled frames.

| Status | Interpretation |
| --- | --- |
| `not_requested` | Zero budget for that method. The observed pair is still available. |
| `single_replicate` | No between-replicate inference. |
| `no_overlap` | No joint frames for the observed term. Its value is unavailable. |
| `constant` | The observed score is forced to zero by constant inputs in every constituent channel. |
| `over_budget` | Full enumeration would exceed the supplied limit. |
| `incomplete` | At least one draw has no score. Missing draws invalidate the summary and tail. |
| `exact` | The specified finite distribution was enumerated completely. |

Inspect `fits`, `draws`, `frame_range`, `missing` and `constant`.
The range includes zero-frame draws. Missing and constant counts use
ordered multiplicities. A supported draw with constant inputs contributes
its actual zero. An unsupported draw never contributes an invented zero.
Only a complete permutation test reports `extreme` and `p_value`.

## What the controls show

The pause starts after 0, 8, 16, 24, 32 or 40 rapid steps. Alternating
the initial rotamer of B balances matching and inverted phases in the
six aligned traces. The common schedule starts both pauses immediately
in every replicate. Displacing one pause changes the last B start from
40 to 24. These are deliberately constructed schedules.

| Six replicates | Common frames | SS | DD | DD upper tail | DD bootstrap SD |
| --- | ---: | ---: | ---: | ---: | ---: |
| Matched pauses | 768 | 0 | 1 | 1/720 | 0 |
| Common schedule | 768 | 0 | 1 | 720/720 | 0 |
| One displaced pause | 768 | 0.0017 | 0.7501 | 4/720 | 0.1772 |
| Matched, every second frame | 0 | — | — | — | — |
| Matched, every third frame | 252 | 0 | 0 | — | — |

With two to six distinct aligned pauses the tails are 1/2, 1/6,
1/24, 1/120 and 1/720. With six and a uniformly random matching,
ties make the two tails bracketing 5% equal to 24/720 and 70/720.
The rejection fraction at 5% is therefore 24/720 for this constructed
null. These numbers do not predict the required sample size in a protein.
Keeping every third frame leaves constant dynamical labels. The measured
zero there gives no evidence against coupling.

The [regression tests](../tests/test_cards_sampling.py) derive DD from
binary entropy and the absolute pause offsets, use a binomial count for
the displaced replicate and refit all 27 ordered draws of a separate
three-trajectory control for every term. At a likelihood cutoff of 5,
refitting makes seven draws constant. Fixing the original labels would
miss six of those draws.
