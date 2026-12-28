---
summary: Compare allosteric reporter dependence conditional on a shared state.
issue: MolI/allomt#61
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [dynamics, statistics]
guard: tests/test_reporter_dependence.py
normative: devguide/reporter_dependence.md
blocked_by: []
supersedes: []
---

# Can a shared state account for reporter dependence?

## What

[AlloMT #61](https://git.uibcdf.org/MolI/allomt/issues/61) addresses
the [dependence question](../METHOD_AUDIT.md#questions-observables-and-gaps)
from the current scientific priorities.

## How

Compare discrete marginal and conditional mutual information before and
after an intervention. Standardize over driver states when support permits.
Enumerate whole-block exchanges within identical driver traces and whole
paired condition swaps under separate exchangeability assumptions.

## Why

Marginal dependence may arise from common motion. A different coupling
in each state can also cancel in the pooled observations.

## What was refuted

Zero marginal information in both conditions can hide a full bit of
change within states. Conversely, a half-bit increase in conditional
information can arise solely from changing the frequency of one state.

## Scope and exclusions

Use fixed categorical definitions and supplied blocks. Exclude state fitting,
automatic selection of independent blocks, contact discovery and causality.

## Acceptance criteria

- Resolve shared motion, state-dependent reversal and redistribution controls.
- Preserve the time order inside every block. Retain missing support,
  untestable permutations and work limits.
- Compare exact small nulls against independent enumeration. Verify branch
  attribution through Ackredit.

## Outcome

The [four controls](../reporter_dependence.md#offline-checks) distinguish
these cases and make missing support explicit. Independent entropy
identities reproduce the estimates on all 255 nonempty binary supports
with equal mass on the occupied cells. An independent SciPy entropy
calculation also reproduced 50 comparisons with nonuniform frequencies
and multiple labels.

Assigning entire blocks in the six-pair reversal gives upper tails of
720/720 and 2/720 and a paired tail of 2/64. In the five-pair example
with two driver traces, filtering all 120 assignments by driver equality
leaves 12. Independent enumeration gives 2/12, 3/12 and 12/32 for the
same three tests. The [regression tests](../../tests/test_reporter_dependence.py)
keep both cases and verify that Ackredit receives the block criterion
only on execution. Sparse samples and real trajectory exchangeability
still require assessment.
