---
summary: Predict a withheld MBP distance width ratio for two new acceptor chemistries.
issue: MolI/allomt#46
status: resolved
opened: 2026-12-26
closed: 2026-12-26
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_mbp_probe_score.py
normative: devguide/mbp_probe.md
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

## Result

The [forecast commit](https://git.uibcdf.org/MolI/allomt/src/commit/06c3acb0c63a8efb4d10aa345ed22b7ec76d68cd)
predicted ratios of 1.042 and 1.134. Neither cutoff allowed a gain
factor of 1.02. After committing and pushing that forecast, we inspected
the average symbols in the two plots. The [readings](../validation/mbp_probe_readings.json)
gave approximately 1.92 and 1.79. The prediction missed the error
limit at both cutoffs across the graphical sensitivity range. Geometry
alone was closer. The [study](../mbp_probe.md) explains why positive
cross-edge weights cannot resolve this deficit with the assumed mapping.

The [forecast guard](../../tests/test_mbp_probe_forecast.py) rebuilds
the forecast without experimental readings. The
[score guard](../../tests/test_mbp_probe_score.py) rejects an altered
forecast, checks the four comparisons and withholds a conclusion for
direct contact or missing averages. The [receipt](../validation/mbp_probe_execution.json)
records both source checks. An unseen receptor is still required for
protein-level validation.
