# Does dependence persist within a common state?

Two remote reporters may both track the same conformational change.
They may also move together in one state and in opposite directions in
another. Pooling frames can hide that second pattern. Use
`compare_reporter_dependence` to measure how much the two reporters
share before and after conditioning on a specified third variable.

## Try a reversal

X and Y each take values zero and one. Z labels two equal populations.
With M present, Y follows X when Z is zero and reverses it when Z is
one. In the reference, each combination of X and Y occurs once per state.

```python
from allomt import ReporterBlock, ReporterPairContext, compare_reporter_dependence

context = ReporterPairContext(
    "model", "source X", "remote Y", "conformation Z", "fixed buffer", "equal frames"
)
x = (0, 0, 1, 1) * 2
z = (0, 0, 0, 0, 1, 1, 1, 1)
before = ReporterBlock(context, "a", None, x, (0, 1, 0, 1) * 2, z, "control")
after = ReporterBlock(context, "a", "M", x, (0, 0, 1, 1, 1, 1, 0, 0), z, "reversal")
result = compare_reporter_dependence(context, modulator="M", blocks=[before, after])
assert result.reference.marginal_bits == result.treated.marginal_bits == 0
assert result.conditional_change_bits == result.standardized_change_bits == 1
assert result.paired_test.p_value is None
```

## Read the three contrasts

All changes are treated minus reference. Use fixed definitions across
conditions, synchronized nonnegative integer labels and a source for
each block. Each frame has the same weight. A longer block contributes
more observations. Preserve time order, align missing frames upstream
and record any exclusions. AlloMT accepts labels from the caller.
State fitting and sampling assessment belong with their providers.

1. `marginal_bits` is the mutual information I(X,Y) across pooled frames
   within one condition. For each occupied cell, sum
   `p(x,y) log₂[p(x,y)/(p(x)p(y))]` using observed frequencies.
2. `by_driver` repeats this calculation within each observed Z state
   and gives the number of frames. `conditional_bits` averages these
   values using that condition's own state frequencies. The difference
   `conditional_change_bits` includes changes of state composition.
3. `standardized_change_bits` averages the within-state differences
   using one common distribution. Each weight is the mean of the two
   observed fractions for that state. The two conditions have equal
   influence even with unequal frame counts. A state seen in only one
   condition appears in `unshared_states` and makes this contrast
   unavailable. The other two contrasts remain descriptive.

## Declare required states

If both conditions miss the same state, the observed state sets can
agree even though the intended ensemble is incomplete. Specify the
required driver labels in the context before comparing observations.

```python
from allomt import ReporterBlock, ReporterPairContext, compare_reporter_dependence

context = ReporterPairContext(
    "model",
    "X",
    "Y",
    "Z",
    "fixed buffer",
    "complete trajectories",
    required_driver_states=(0, 1),
)
x = (0, 0, 1, 1)
z = (0, 0, 0, 0)
blocks = (
    ReporterBlock(context, "a", None, x, (0, 1, 0, 1), z, "reference"),
    ReporterBlock(context, "a", "M", x, x, z, "treated"),
)
result = compare_reporter_dependence(context, modulator="M", blocks=blocks)
assert result.unshared_states == ()
assert result.unobserved_required_states == (1,)
assert result.conditional_change_bits == 1
assert result.standardized_change_bits is None
```

The optional labels must be distinct nonnegative integers. They define
minimum coverage. Additional observed states still contribute, and any
state present in just one condition still prevents standardization. The
default empty tuple checks observed support alone. Neither missing-state
diagnostic changes the estimates on observed frames or the test of the
raw contrast. A single visit satisfies presence but leaves precision open.
[Sampling controls](reporter_sampling.md) quantify this distinction.

The information measures follow [Cover and Thomas, chapter 2](https://onlinelibrary.wiley.com/doi/10.1002/047174882X.ch2).
The common weights and the specific trajectory matching below are AlloMT
choices. [Ackredit](scientific_credit.md) also credits
[Winkler and colleagues](https://pubmed.ncbi.nlm.nih.gov/26074200/)
for restricted block permutations when an exact test runs.

## Choose a valid exchange

The default `max_permutations=0` reports estimates only. A positive
integer sets a separate work limit for each exact test. Choose it after
checking exchangeability. Repeated frames, contiguous segments and
overlapping windows do not establish independent replicates.

- **Within a condition**, the upper tail counts conditional information
  at least as large as observed. Hold X and Z fixed. Exchange complete Y
  sequences among independent blocks with identical ordered Z traces.
  Matching occupancies alone are insufficient. Each such group of size
  n contributes n! assignments to their product. Use this null only if
  the Y traces are exchangeable given the fixed traces under the null.
- **Across conditions**, `paired=True` requires matching block IDs and
  lengths. For each independent pair, either keep or swap its two whole
  (X, Y, Z) records. Count absolute changes in raw conditional information
  at least as large as observed over the 2ⁿ assignments of n pairs. This
  requires exchangeability of the two conditions within each pair under
  the null. It tests a contrast sensitive to composition. There is no
  test of the standardized change. Select `test_within=False` when only
  the paired exchanges are justified.

Both tests preserve time order inside every sequence. `exact` includes
the identity and counts ties, even when distinct assignments repeat the
same labels. Floating-point ties use relative tolerance 10⁻¹² and absolute
tolerance 10⁻¹⁴ bits. The p-value is `extreme / permutations`.
`not_requested`, `no_exchanges` and `over_budget` leave the p-value
unavailable. No partial or random subset is evaluated.

## Offline checks

Run `PYTHONPATH=src python -B -S examples/compare_reporter_dependence.py`
from the checkout to reproduce the [four controls](../examples/compare_reporter_dependence.py).

| Control | Marginal bits | Conditional bits | Common-weight change in bits |
| --- | --- | --- | --- |
| Shared motion becomes residual dependence | 1 → 1 | 0 → 1 | +1 |
| Reversal across states | 0 → 0 | 0 → 1 | +1 |
| Only the fraction in state one changes | 0.046 → 0.456 | 0.25 → 0.75 | 0 |
| Disjoint states | 0 → 1 | 0 → 1 | Unavailable |

The reversal uses six pairs of blocks, with each frame repeated twice.
The upper tails are 720/720 in the reference and 2/720 with M. The
paired tail is 2/64. Dropping the repeated copies preserves these tails.
These constructed counts check enumeration. They provide no experimental
evidence for an allosteric mechanism.

## Limits

Empirical information estimates can be biased upward in sparse tables.
Check state coverage, sensitivity to label definitions and independent
blocks. A zero within-state value can follow from a constant reporter.
Information measures dependence without identifying the sign of a
relationship. Inspect the joint observations for reversal. Conditioning on
a variable affected by both reporters can induce dependence. Even a
reproducible contrast leaves direction, physical pathways and functional
relevance open. See the [method audit](METHOD_AUDIT.md#questions-observables-and-gaps)
for complementary measurements.
