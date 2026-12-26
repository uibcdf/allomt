---
summary: Compare minimum mapped recall per subunit on four additional families.
issue: MolI/allomt#38
status: resolved
opened: 2026-12-26
closed: 2026-12-26
severity: medium
verification: reproduced
area: [site-recovery, validation]
guard: tests/test_subunit_recall_panel.py
normative: devguide/subunit_recall.md
blocked_by: []
supersedes: []
---

# Minimum recovery on each side of an interface

## Question

The [previous comparison](../interface_site_recovery.md) admitted a pocket
recovering 2/9 and 7/9 groups in glycogen phosphorylase B. Would a higher
minimum improve the weaker side of a match without losing sites?
[AlloMT #38](https://git.uibcdf.org/MolI/allomt/issues/38) covers structural
localization. These measurements cannot establish functional effects.

## Plan fixed before pocket detection

Use the [pinned protocol](../validation/subunit_recall_protocol.json).
Reference inspection confirmed two contacting chains in each of four
additional families. Count the tryptophan repressor, CAP, hemoglobin and
transthyretin once each. Keep the earlier GPb, NMDA, GluA2 and two
TcTIM definitions separate as development controls. The sample is small
and selected for available structures and mappable contacts.

Use frame zero and assembly 1. Recompute heavy-atom contacts within 4 Å
for one ligand instance per bound structure using MolSysMT without PBC.
For 3TCT keep the single conformer read by MolSysMT (3MI C 128, alternate A,
occupancy 0.25). Match Cα groups by the declared chain map, author number
plus the source-chain offset (zero where omitted) and amino acid identity.
Apply the detector to all listed protein chains of the other structure.
Require only the chains in the reference contacts. Never pool mappings,
ligand copies or pockets. Freeze all native TopoMT fpocket4 pockets and
descending geometry ranks before the threshold comparison.

Hold mapping coverage at 50% globally and on each contacting subunit.
For each candidate and eligible mapping require at least one hit per
subunit. Compare this rule with additional inclusive recall floors of
25%, 50%, 75% and 100%, always dividing hits by mapped positions on
that subunit. Keep positive Jaccard, filter before maximization, retain
ties and assess the same top three geometry ranks. Track match changes,
the weakest side among tied winners, the best attainable minimum and
outcomes for every case, including misses and unresolved references.

## Interpretation and acceptance

Flag a stricter floor for independent follow-up only if it improves the
weakest winning side in at least one additional family, preserves every
baseline match at the family level and retains every baseline top-three
success. A lost match means the family has no qualifying pocket left.
Count replacements separately. This screen cannot select a default.

Preserve both existing behaviors. Guard threshold boundaries, partial
mapping, alternative correspondences, ties and mixed panel criteria.
Supply an offline replay, coordinate verification, input provenance and
a report of the paired changes and limitations.

## Outcome

The [paired comparison](../subunit_recall.md) supports keeping the
one-hit rule when checking interfaces. Of 130 pockets, 14 passed that
rule, eight passed 25% and six passed 50%. All three rules recovered
the same three of four families among the first three geometry ranks.
At 75% the weaker side improved in transthyretin, but the winner moved
to rank four. Full recall retained only the tryptophan repressor.
Hemoglobin had one-sided hits throughout. No threshold met the three
conditions for follow-up. The sample cannot establish specificity.

The [execution receipt](../validation/subunit_recall_execution.json)
records identical portable and structural reports. Both earlier reports
also reproduced. The [API tests](../../tests/test_interface_site_recovery.py)
protect the two denominators and selection order. The
[panel tests](../../tests/test_subunit_recall_panel.py) check original
indices, misses, ties, controls and the paired decision.
