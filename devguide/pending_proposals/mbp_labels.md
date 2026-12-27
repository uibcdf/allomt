---
summary: Test how local orientation and steric access affect the MBP width discrepancy.
issue: MolI/allomt#47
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

# Do mobile probes recover the missing broadening?

## What

[AlloMT #47](https://git.uibcdf.org/MolI/allomt/issues/47) follows
[#41](https://git.uibcdf.org/MolI/allomt/issues/41) and
[the MBP probe comparison](../mbp_probe.md). Test whether a simple
model for the positions of the two labels could explain the width
ratios. Use the same geometry for both chelates to expose what a
common representation can and cannot capture.

## How

The [protocol](../validation/mbp_labels_protocol.json) fixes two
rotating links per site and a sensitivity grid before calculating their
effects. Represent the Acd centre at 322 and the metal at 278. Use
MolSysMT coordinates and distances on 1OMP and 1ANF. Compare identical
local orientation indices with state-specific steric filtering. Remove
maltose from the bound structure to test direct occlusion separately.
Track the mean and dispersion and how much of the variance is explained
by each centre. Reuse the remote pair, controls and mechanical predictions
from #46. Bound the attainable ratio for any independent mixture of
the two variance sources.

## Why

[Zagotta et al.](https://doi.org/10.1016/j.bpj.2024.01.033) modelled
label positions with custom rotamer ensembles. Their experiment measures
distances between probes. A constant variance from probe mobility can
only dilute the change predicted for the Cα pair. A state-dependent
variance could change the prediction in either direction.

## What was refuted

The [fixed-geometry bound](../mbp_probe.md#why-stronger-springs-cannot-recover-the-missing-broadening)
rules out rescuing the constant-noise prediction by strengthening
positive ligand springs alone.

## Scope and exclusions

The observed MBP results are known. Keep this a retrospective diagnostic.
The two-link model is a geometric assumption, without chemistry-specific
force fields, optical dipoles, sampling errors or fitted populations.
Reserve [SthK](https://elifesciences.org/articles/106892) as a candidate
for a future test. Its eligibility remains unknown.

## Acceptance criteria

Keep the primary result, numerical and geometric sensitivities, controls,
source checks, portable replay, regression tests and execution record.
Retain failures to approach the measurements. Leave independent protein
validation open under #41.
