---
summary: Assess functional recovery in an exact double-mutant cycle.
issue: uibcdf/allomt#14
status: active
opened: 2026-12-03
closed:
verification: asserted
area: [scientific-design, p04]
guard:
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
