---
summary: Assess functional recovery in an exact double-mutant cycle.
issue: uibcdf/allomt#14
status: resolved
opened: 2026-12-03
closed: 2026-12-03
verification: reproduced
area: [scientific-design, p04]
guard: tests/test_functional_mutation.py
normative:
blocked_by: []
supersedes: []
---

# Allosteric mutation rescue

## What

Evaluate recovery of an affected construct's allosteric response after adding
a second substitution. Record epistasis and preservation of the unmodulated
response as distinct observations.
[AlloMT #14](https://git.uibcdf.org/MolI/allomt/issues/14)

## How

Compare the reference, both single mutants and their exact double mutant on
one declared functional scale. Require directional improvement and test whether
the double is within tolerance of the reference or remains deficient.

## Why

A favorable epistasis contrast can accompany insufficient recovery. Recovery
at one modulator exposure can also coexist with changed unmodulated function.

## What was refuted

An additive expectation alone cannot determine reference restoration. The
reference comparison and the observed addition to the affected single supply
different criteria.

## Scope and exclusions

Support observed four-arm modulation and fixed-probe responses. Exercise nine
LacI mutation cycles at two IPTG concentrations in a matched reporter context.
Keep interpretation on the supplied endpoint scale.
[Primary study](https://doi.org/10.1073/pnas.1907869116)

## Acceptance criteria

- Preserve the exact constructs, source readouts and assay context.
- Distinguish passes, failures and uncertainty for the recovery criteria.
- Retain evaluable edges when a construct readout is missing.
- Reproduce the published observations and independently check the decisions
  and descriptive bounds.

## Technical closeout

Exact source `cf71170` reproduced 18 published-data cases and two evidence
controls. The independent check reconciled 48 means and SEMs with 518 processed
replicate rows. It reproduced all contrasts, descriptive bounds and decisions
from the source observations.
[Execution receipt](../validation/laci_mutation_rescue_execution.json)

The nine 25 µM cases excluded the declared directional deficit. At 1,000 µM
four cases failed the minimum improvement and five remained unresolved. In
the Y20I–Q294V case, positive epistasis coexisted with unresolved improvement
and a failed probe-only requirement. The Q21M–Q294V controls established which
decisions survive withholding a candidate single or double response.
[Replay and interpretation](../mutation_rescue.md)

The 154 scoped tests passed. Analytic cases guard full and partial rescue,
overcorrection, confirmed failure, unknown bounds, exact input matching and
preservation of the original epistasis computation.
[Regression guard](../../tests/test_functional_mutation.py)
