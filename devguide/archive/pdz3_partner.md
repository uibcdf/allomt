---
summary: Separate atom coverage from the mobile peptide effect in the PSD-95 PDZ3 mutation panel.
issue: MolI/allomt#43
status: resolved
opened: 2026-12-26
closed: 2026-12-26
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_pdz3_partner.py
normative: devguide/pdz3_partner.md
blocked_by: []
supersedes: []
---

# PDZ3 mutation cycles

## What

[AlloMT #43](https://git.uibcdf.org/MolI/allomt/issues/43) tests a
[peptide control for #41](https://git.uibcdf.org/MolI/allomt/issues/41#issuecomment-16901).
The published affinities and the observed and shared complex contrasts
are known. Use the [fixed protocol](../validation/pdz3_partner_protocol.json)
for a calibration of the additional comparisons.

## How

Let D(x) = double − G330T − H372A + WT. For each ligand, compute
D(ln Kd) on the four matched measurements in
[McLaughlin et al., Fig. 4f](https://pmc.ncbi.nlm.nih.gov/articles/PMC3991786/).
Positive means a higher Kd than the multiplicative expectation. Report
the Kd ratio T-2F over CRIPT for each variant and the difference between
the two log contrasts. Use the printed errors for sensitivity only.
Require a positive lower value in every perturbation. Do not infer
replicate covariance or confidence.

Keep the free structures as inventory controls. For each complex, measure
R(330,372) for the receptor at bound coordinates alone (B) and with the
mobile peptide (C). Use MolSysMT maps, BindingMT heavy atom contacts and
ElastNetMT relative fluctuations. Check the full projection against
relaxed reduction. Keep the provider quartet as a separate reference.
Report D(B), D(C) and D(C − B) for every complete structural cycle.
Missing arms preclude the corresponding contrast.

Cross observed and common coverage independently for each chain in T-2F.
Compare the change from matching one chain while holding the other fixed
and the remaining interaction. Repeat after switching just the six
consecutive 5HED loop positions 329–334 from location A to B. They share
the same deposited occupancy split. This local perturbation tests
coordinate sensitivity without proposing a new physical state.

## Why

A large D(C) can arise in the receptor alone. For each term, report
signs across maps and loop choices, treating absolute values up to
the declared numerical tolerance as zero. Only a common nonzero sign
across all choices counts as directionally stable. Keep magnitudes
visible even if the signs agree.

## What was refuted

A missing CRIPT double in the structural panel does not imply a missing
affinity. The functional modulation protocol in
[#14](https://git.uibcdf.org/MolI/allomt/issues/14) needs different
experimental conditions. Here the ligands are alternative binding probes.

## Scope and exclusions

Neither residue in the pair is independent of the substitutions. Flag
direct contacts at either endpoint. Without an independent remote
measurement, leave functional support unresolved regardless of the
contrasts. Make no prediction, energy conversion or claim of reproducing
a published figure.

## Acceptance criteria

Verify the nine inputs and all identities. Preserve missing arms, compare
the provider controls within tolerance, independently recompute cycles and
protect the interpretation with an offline replay and tests. Record the
actual provider versions and evidence limits. Leave the broader partner
comparison open in #41.

## Outcome on 26 December 2026

The [study](../pdz3_partner.md) and [receipt](../validation/pdz3_partner_execution.json)
cover the nine structures and eight affinity estimates. Peptide coverage
accounts for the entire change in D(C) within tolerance at either loop
choice. Only the complex contrast retains its direction across all eight
comparisons. Subtracting the receptor baseline reverses the sign in one
of the four combinations of loop and peptide coverage for either receptor
map. The measured preference switches between WT and the double. Neither
this switch nor the direct contacts resolve a remote response.

The [tests](../../tests/test_pdz3_partner.py) check the exact substitutions,
missing structures, all 256 assay perturbations, separate effects of matching
each chain, the sign reversal and tolerance. They prevent interpreting
the sign of D(C) alone as evidence for a peptide contribution. Keep
the provider quartet as a separate reference on its original two maps.
