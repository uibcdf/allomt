---
summary: Separate three sources of change in reporter variance across a matched intervention.
issue: MolI/allomt#56
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [dynamics, validation]
guard: tests/test_reporter_fluctuations.py
normative: devguide/reporter_fluctuations.md
blocked_by: []
supersedes: []
---

# Which changes can explain a broader reporter?

## What

[AlloMT #56](https://git.uibcdf.org/MolI/allomt/issues/56) continues
[P08](../PROPOSED_EXTENSIONS.md#p08--dynamic-and-condition-dependent-mechanisms)
from the [five controls](../METHOD_AUDIT.md#five-controls). The researcher
asked us to continue while [GPU scheduling](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/20)
is under review. This method uses supplied moments and needs no cluster.

## How

Compare distributions of the same dimensionless reporter in matched
states. Use the law of total variance. Split the total change into
population, conditional variance and state mean contributions. Average
the two orders of replacing populations and conditional moments.
Retain the forward population-only comparison as a separate quantity.

## Why

The F control has unchanged mean and variance increasing from 1 to 4.
Test whether other changes can produce both numbers. Preserve the other
four controls and the distinction between measured and forecast quantities.

## What was refuted

The identical marginal moments of the three examples fail to identify
which component changed. Equal total variance can also hide opposing
within-state and between-state contributions.

## Scope and exclusions

Use complete, mutually exclusive states and paired block summaries.
LandscapeMT retains responsibility for sampling and state estimation.
Exclude physical entropy, rates, causal pathways and functional sign.
Keep the experimental mask on the previous molecular studies.

## Acceptance criteria

- Reproduce all five controls. For three cases with mean zero and variance
  changing from 1 to 4, recover exactly one contribution of +3 in turn.
- With equal state weights, centers ±1 becoming ±2 and conditional variance
  dropping from 3 to 0, recover opposite contributions at fixed total.
- Check mixed inputs, direction reversal, relabeling, large offsets, missing
  support, inconsistent definitions and normalization. Verify totals against
  independently pooled distributions.
- Demonstrate whole-pair exchanges for independent analytical blocks.
  Distinguish the illustrative null from a claim about molecular data.

## Outcome

The [operation and example](../reporter_fluctuations.md) reproduce the
three isolated effects, cancellation and a mixed change. The
[guard](../../tests/test_reporter_fluctuations.py) recomputes variance
from individual observations in 729 ordered comparisons and checks the
three-state result against all six replacement orders. For the six
constructed pairs, SciPy 1.18.1 independently reproduced the two-sided
tails of 2/64 and 64/64 using the signed differences, sum statistic and
exact paired permutations. The implementation needs no new dependency.
Molecular validation and real sampling uncertainty remain open.
