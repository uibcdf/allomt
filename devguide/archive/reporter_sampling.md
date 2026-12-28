---
summary: Quantify sampling bias, incomplete coverage and exact paired detection probabilities.
issue: MolI/allomt#62
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [dynamics, statistics]
guard: tests/test_reporter_sampling.py
normative: devguide/reporter_sampling.md
blocked_by: []
supersedes: []
---

# When can sparse sampling imitate a change in dependence?

## What

[AlloMT #62](https://git.uibcdf.org/MolI/allomt/issues/62) follows
[the reporter comparison](../reporter_dependence.md). Check finite-sample
bias and the resolution of the paired test. Allow an explicit declaration
of states required for a common-weight comparison.

## How

Use fair independent labels for the bias calculation. Compare 16/16
with 28/4 observations across two states. For coverage, use a state
with probability 1/8 and repeat observations in time. For paired
tests, assign one independent and one reversing block per pair. Assign
the reversing block to treatment with probability 1/2, 3/4 or 1.
Count rejections at a two-sided threshold of 0.05 over the assignment
distribution. Include a deliberate error that treats copies as new pairs.

## Why

Missing the same state in both arms is invisible to a comparison of the
observed supports. Duplicating frames cannot create new independent pairs.

## What was refuted

Common weights alone do not remove the expected change under independence.
Matching both state counts removes the mean change in this control while
increasing the standard deviation. Repeating observations within a block
leaves the resolution of the paired test unchanged.

## Scope and exclusions

Use known discrete distributions. Do not fit states, infer independent
blocks, select a universal sample size or infer a biological mechanism.

## Acceptance criteria

- Verify the null information expectations independently and test the
  effect of repetitions at fixed frame count.
- Preserve estimates and report lost coverage, including a required
  state absent from both arms, without changing undeclared comparisons.
- Reproduce rejection probabilities with independent counts and distinguish
  false positives from the ability to detect a real change.
- Verify executed branch credit, the offline example and the prior controls.

## Outcome

The [analytical results](../reporter_sampling.md) show a 0.041070 bit
mean common-weight increase when the true dependence stays zero. In
the trapped one-block control, both arms miss the same state with
probability 78.125%. Declaring required states catches the gap. Three
pairs cannot reject at 5%. Mislabeling copies as six independent pairs
raises false positives to 25% in the specified null.

An independent entropy calculation matched means and standard deviations
on 5,664 tables. Propagating probabilities over the current and visited
states reproduced the nine coverage cases. The binary entropy of the
known mixture and binomial tails reproduced all seven paired designs.
The [tests](../../tests/test_reporter_sampling.py) protect the support
distinction, exact probability checks and credit through Ackredit.
These checks provide no evidence of independent equilibrium starts
or detectable effects on a molecular trajectory.
