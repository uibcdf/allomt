---
summary: Compare projected MBP distance fluctuations with remote reporters and a separate MCS2 binding assay.
issue: MolI/allomt#44
status: resolved
opened: 2026-12-26
closed: 2026-12-26
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_mbp_maltose.py
normative: devguide/mbp_maltose.md
blocked_by: []
supersedes: []
---

# Maltose and two remote surfaces of MBP

## What

[AlloMT #44](https://git.uibcdf.org/MolI/allomt/issues/44) covers the
small ligand comparison under [#41](https://git.uibcdf.org/MolI/allomt/issues/41).
The [protocol](../validation/mbp_maltose_protocol.json) fixes the scoring
after inspecting the measurements, structures and distances from the
reporters to the sugar. Use it as a calibration.

## How

Map mature chain A in 1OMP and 1ANF with MolSysMT and keep both linked
sugars together. Use BindingMT to find direct contacts. Use ElastNetMT
ANM distance fluctuations for the free receptor A, the bound receptor
alone B, local reinforcement I and the same coordinates with mobile
maltose C. Keep all positive modes. Check the six rigid modes and the
projection after relaxing the ligand and reversing receptor node order.
Confirm the weight increment in I against the number of cross edges in C.

[Zagotta et al., Table 1](https://elifesciences.org/articles/70236#table1)
motivate a narrowing at the dihistidine probe. Score both 295–233 and
295–237 as separate Cα proxies for this one probe. Use 295–237 and
322–309 for the two cysteine probes. Keep the crystal distance change
separate from the dispersion. Compute the model log width ratio as half
the logarithm of the ratio of projected variances to A. Compare absolute
errors against the log ratio of the two reported widths. A strict
advantage must hold at both extremes of the one-SEM sensitivity range.
For absolute errors on a line this covers the intervening values.
Keep sample counts and SEMs visible.

Apply the matching limits in the protocol to all three pairs, excluding
residues within four sequence positions of any anchor. Match before
mechanical scoring and keep controls fixed. Compare (B − C) / B on
the variance scale with the matched median. Use the numerical tolerance
for each strict inequality. Exclude a pair if either endpoint touches the
sugar by heavy atoms or by an ANM edge at the tested cutoff. The primary
decision requires both dihistidine proxies at both primary cutoffs to
pass both the control and error criteria. Report each perturbation
separately. A failed map or physical check precludes a decision.

## Why

[Rizk et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3077571/)
provide a separate functional readout of binding by the MCS2 antibody.
Check both chains against the sugar and the receptor in 3PGF. Compare
the observed epitope with each crystal geometry before assigning any
role to the ligand nodes. Keep changes in geometry and affinity distinct.

## What was refuted

PTP1B exchange measurements would require a link from fluctuations to
exchange. The MBP data include both mean distance and dispersion.
The two MBP labels at the lip use different acceptors and give different
width trends. Pooling them would hide that sensitivity.

## Scope and exclusions

The tmFRET constructs include W340A at the ligand site. The networks
omit the labels and use the crystal sequences. They cannot resolve
absolute widths, a causal link to affinity or transport. The antibody
structure serves only to map the interface. The separate protein partner
intervention stays open under #41.

## Acceptance criteria

Preserve source identities and gaps, exact matches and contact exclusions,
portable observations, the independent affinity ratio and the actual
outcome for each label. Check sensitivities, a documented coordinate
replay and regression tests. Leave the broader partner question open.

## Outcome on 26 December 2026

The [calibration](../mbp_maltose.md) failed the primary criterion.
All four primary unit-weight comparisons exceeded their matched median,
but just one improved the point error over both B and I. None retained
an advantage across the width range. Ser233 enters the 15 Å footprint.
The two acceptor chemistries give different width trends for a shared
backbone pair. Keep both estimates and the W340A construct mismatch.

The 13.4-fold MCS2 preference and closer epitope geometry in 1ANF supply
separate binding and structural evidence. Met330 contacts both partners
under every tested definition. The [regression guard](../../tests/test_mbp_maltose.py)
requires the shared residue check even with zero antibody–sugar contacts.
It also distinguishes a selective variance drop from success against
the alternatives over the experimental range. The [receipt](../validation/mbp_maltose_execution.json)
retains the coordinate checks. The protein partner intervention and
independent predictive validation remain open under #41.
