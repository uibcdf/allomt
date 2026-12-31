---
summary: Compare unlabeled contact-network scores for the light-regulated DHFR mutation panel.
issue: MolI/allomt#84
status: resolved
opened: 2026-12-30
closed: 2026-12-30
severity: medium
verification: reproduced
area: [communication, validation]
guard: tests/test_dhfr_communication_study.py::test_live_dhfr_predictions_measurements_and_credit
normative:
blocked_by: []
supersedes: []
---

# Prospective comparison of communication scores in DL121 DHFR

## What

[AlloMT #84](https://git.uibcdf.org/MolI/allomt/issues/84) qualifies a
published experiment for comparing two residue prioritization criteria.
McCormick and colleagues measured the light response of a DHFR–LOV2 fusion
across a point mutation library. Figure 3 source data and Supplementary
file 1a supply growth and kinetic observations, respectively.
[McCormick et al. (2021)](https://doi.org/10.7554/eLife.68346)

## How

Use the deposited wild-type DHFR chain A of [1RX2](https://www.rcsb.org/structure/1RX2)
for geometry. Its Cα axis has one selected atom per author position 1–159.
Use alternate location A where applicable. Take residue 121 (Gly) as
the primary end of the insertion bond, with 120 (Glu) as the sensitivity
case, and Asp27 as the receiving end. Exclude both flanks and Asp27
from intermediate rankings. Use a Gaussian network with one node per
Cα and an 8 Å cutoff, with separate 7 and 9 Å sensitivity settings.
Include all positive modes. Compare on the same eligible contact graph.

Retain up to five simple paths by correlation product, and record the
top five intermediate currents. Resolve equal scores by author position
for display. Retain unit-conductance current as the contact-only control.
Calculate degree, the sum of Euclidean distances to the two ends, and
the sum of shortest hop distances to the two ends on the eligible graph.
Record final edges shared by the ranked paths as evidence about
redundancy. Check whether current nominees sit off the leading path
across contact cutoffs and source choices.

## Why

Activity changes between light and dark provide a functional observable
independent of the scored contacts. Growth is a proxy and can be
confounded by baseline activity. Carry the paired biochemical turnover
measurements as a distinct, selected subset. System-specific predictive
accuracy needs its own fixed evaluation after this screen.

## What was refuted

The five Abl deposits already fit the shared-edge explanation. They
cannot resolve the comparison on their current structural endpoint.
[Results](../ensemble_site_relay_panel.md)

## Scope and exclusions

Work starts with prediction inputs and source metadata. Keep variant
outcomes out of the screen. The deposited wild-type structure models
the DHFR domain with its native backbone connectivity. It carries neither
the LOV2 insertion nor the geometry of the lit and dark fusion. Current
and path scores are unsigned, so a follow-up compares to magnitude of
the light-response change. The model does not specify its direction.

## Acceptance criteria

Verify the mapped inputs, contact construction, comparative predictions
and method credit. Record any discordance, sensitivity and remaining
requirements for independent evaluation.

## Outcome

The [case guide](../dhfr_communication.md) records the verified data
identity and the results at all six settings. The guard checks the
primary path and top current as well as whether the structure-only
run earns only the relevant references. The 8 Å model ranked a path via
14 and 7 first. Positions 24 and 25 had the highest current scores.
The [follow-up #85](dhfr_route_evaluation.md) applied the measurement
rules fixed after this screen.
