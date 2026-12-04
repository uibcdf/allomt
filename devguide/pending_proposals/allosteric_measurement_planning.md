---
summary: Plan measurements under a budget to resolve allosteric design decisions.
issue: uibcdf/allomt#11
status: active
opened: 2026-12-03
closed:
verification: inspected
area: [scientific-design, p06]
guard:
normative:
blocked_by: []
supersedes: []
---

# Measurement planning for allosteric design

## What

Choose a set of proposed measurements that can resolve the criteria blocking
candidate selection at declared exposures.
[AlloMT #11](https://git.uibcdf.org/MolI/allomt/issues/11)

## How

Read gaps from joint and dose-selectivity decisions. Match each declared
measurement with the criteria its results can address. Choose a portfolio
under a shared cost bound and report its coverage and conditional outcomes.
[Planning contract](../measurement_planning.md)

## Why

Unresolved decisions can require one missing comparator readout or a
combination of compatible observations. The design task needs to know which
measurements could change selection and what would remain pending.

## What was refuted

A successful functional readout alone leaves the joint BINA objective
unresolved because the occupancy range crosses its threshold. A failure in
either required criterion would reject the exposure.

## Scope and exclusions

Plan from declared evidence requirements and proposed measurements and costs.
P06 retains its broader application to simulations, mutations and mechanistic
hypotheses. Execution and assay design retain their scientific owners.

## Acceptance criteria

- Preserve the precise exposure, criterion and evidence reason for each gap.
- Enforce the declared budget, charge each shared proposal once and state
  what would be required to confirm or reject each exposure.
- Exercise recovery of the masked BINA comparator measurement and the
  complementary functional and conformational gaps in the joint BINA report.
