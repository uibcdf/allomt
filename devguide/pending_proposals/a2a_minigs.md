---
summary: Test a remote agonist site after adding mobile mini-Gs to two A2A receptor copies.
issue: MolI/allomt#45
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

# Mini-Gs and the NECA site of human A2A

## What

[AlloMT #45](https://git.uibcdf.org/MolI/allomt/issues/45) covers the
protein partner calibration in [#41](https://git.uibcdf.org/MolI/allomt/issues/41).
Does adding mini-Gs selectively reduce the distance variance between
Thr88 and Asn253? Both contact NECA across the orthosteric site.
Keep Asn253 to His278 as a secondary comparison.

## How

Use the [protocol](../validation/a2a_minigs_protocol.json) fixed after
inspecting contacts and published competition measurements. Match receptor
positions across [2YDV](https://www.rcsb.org/structure/2YDV) and both
[5G53](https://www.rcsb.org/structure/5G53) copies. Map the full observed
sites first. Choose controls that match the geometry in both copies before
evaluating projected variances. Use the same controls throughout.

Use MolSysMT and BindingMT for the structures and contacts. Compare
the reference, extracted receptor, local reinforcement and mobile partner
in ElastNetMT. Check for six rigid modes, identical receptor edges and the
added spring budget. Verify the reporter projections with balanced loads.
Repeat at both cutoffs with the observed agonist and with common partner
coverage as separate sensitivities.

## Why

[Carpenter et al., Figure 1b](https://doi.org/10.1038/nature18966) measured
agonist competition in membranes. The assay supplies evidence of an
affinity change. Whether the particular model predicts a local change
in variance requires a different measurement.

## What was refuted

An independently measured endpoint can still share contacts with the
perturbation, as in [MBP](../mbp_maltose.md). Test both kinds of contact
before interpreting the site. The reference also differs at four common
positions including residue 89 next to Thr88. Keep the geometric
comparison separate from adding a partner at fixed coordinates.

## Scope and exclusions

The crystal copies share an experiment. Do not pool them as independent
replicates. Preserve unobserved regions, differences in constructs and
the absence of a membrane in the model. No affinity, mechanism, rate or
activation prediction follows from a projected variance.

## Acceptance criteria

Require a replay, raw measurements, source verification, tests and an
execution record. Retain any failed or ineligible comparison. Leave
independent prediction under #41.
