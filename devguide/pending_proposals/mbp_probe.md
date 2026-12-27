---
summary: Predict a withheld MBP distance width ratio for two new acceptor chemistries.
issue: MolI/allomt#46
status: open
opened: 2026-12-26
closed:
severity: medium
verification: asserted
area: [mechanics, validation]
guard:
normative:
blocked_by: []
supersedes: []
---

# Can mobile maltose improve a held-out prediction?

## What

[AlloMT #46](https://git.uibcdf.org/MolI/allomt/issues/46) applies the
[partner comparison](../partner_comparisons.md) from
[#41](https://git.uibcdf.org/MolI/allomt/issues/41) to MBP with Acd
at 322 and a metal chelate at 278. The [protocol](../validation/mbp_probe_protocol.json)
defines the endpoint and all thresholds before computing the forecast.

## How

During selection, inspect bibliographic records, construct and assay
identities, counts, figure descriptions and structural clearance. Filter
source text before display. Leave plotted outcomes and numerical widths
unread until the protocol, mechanics and numeric predictions are committed.
Use [Zagotta et al. (2024)](https://doi.org/10.1016/j.bpj.2024.01.033),
panels 2C and 4D. Read average widths at 0 and 3 mM maltose separately
for each acceptor. Retain pixel coordinates and test graphical sensitivity.

Reuse the MolSysMT, BindingMT and ElastNetMT measurements from the
[small ligand design](../mbp_maltose.md) on a new pair. Match ten
controls where possible. Exclude the four probe positions and their
sequence neighbours. Forecast log width ratios with no fitted parameters.
The primary mapping attributes all apo variance to the reporter separation,
giving the largest distinction the models can achieve under the additive
noise assumption. Also test one half and one quarter.

## Why

A change in the model need not improve a prediction. Compute the largest
possible reduction of absolute log error before seeing the experimental
values. A factor of 1.10 sets the error limit. A gain factor of 1.02
requires a visible fraction of this tolerance on the log scale. Both
are design choices for this test.

## What was refuted

A lack of direct atomic contacts alone is insufficient. In
[3ETQ](https://www.rcsb.org/structure/3ETQ), Ser563 of the candidate
[HCN2 pair](https://pmc.ncbi.nlm.nih.gov/articles/PMC5570514/) lies
within 9 Å of cAMP by the Cα to ligand criterion. In MBP the 295–211
pair also has a direct spring. Retain its clearance as an exclusion check.

## Scope and exclusions

The study reuses the same protein, sugar, laboratory, donor positions
and structures as #44. The two acceptors share a structural prediction.
This is a retrospective transfer across probe pairs and chemistry.
It cannot establish transfer to another receptor or population changes.
Leave independent protein validation under #41.

## Acceptance criteria

Commit a verifiable forecast before reading the measurements. Preserve
negative or unresolved results. Require a standard-library replay,
a coordinate check, a traceable comparison with the primary article,
tests, and an execution record.
