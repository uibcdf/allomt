---
summary: Measure how the bound contact distance changes interface recovery on fixed pockets.
issue: MolI/allomt#39
status: resolved
opened: 2026-12-26
closed: 2026-12-26
severity: medium
verification: reproduced
area: [site-recovery, validation]
guard: tests/test_interface_distance.py
normative: devguide/interface_distance.md
blocked_by: []
supersedes: []
---

# Sensitivity to the reference contact distance

## Question

[AlloMT #39](https://git.uibcdf.org/MolI/allomt/issues/39) follows
[the four-family study](../subunit_recall.md). Does the hemoglobin
miss persist at 3.5 and 4.5 Å? Does requiring 75% recall on each
side still move the best transthyretin match from rank three to four?
The 4 Å outcomes were known when we selected these questions.

## Plan fixed before measuring alternative distances

Use the [protocol](../validation/interface_distance_protocol.json).
Keep the 130 pockets from the four primary families fixed. Use GPb,
GluN2A/GluN1, GluA2 and TcTIM as separate controls. For TcTIM use
the geometric BTS contacts on B401, matching ROAD at 4 Å. Q-BioLiP
supplies a distinct list with no specified rule for changing its radius.
Do not simulate an alternative database annotation.

Recompute only the bound heavy-atom contacts with MolSysMT at 3.5,
4 and 4.5 Å. Use the original frame, assembly, ligand instance, protein
chains and nonperiodic convention. Use each declared correspondence
and source-chain numbering offset to project new contacts onto the
original receptor. Verify the same receptor group axis, nested contacts
and exact 4 Å readback. Reuse every pocket and rank. Never merge
symmetry copies, ligand poses or pockets.

If a contacting subunit at 4 Å has no contacts at another distance,
mark the interface reference unresolved at that distance. Record the
missing side and retain the observed contacts. Any new contacting
chain must meet the same rule as every other side. For existing
contacts retain unmapped positions in the mapping denominator. Apply
the 50% mapping floor globally and per subunit. Compare one hit per
side with 25%, 50%, 75% and full mapped recall, before maximizing
positive Jaccard. Keep all ties and the original geometry ranks.

## Endpoints and acceptance

Report the number of resolved primary references and recoveries among
them for each distance and rule. Keep losses of evaluability separate
from detection and ranking failures. Compare winning pockets, mappings,
ranks and outcomes against 4 Å only where both references resolve.
A stable hemoglobin miss requires a resolved reference and zero pockets
spanning the site at all three distances under the one-hit rule.
A stable transthyretin change requires the rank-three to rank-four
switch at 75% relative to one hit at all three distances.

Reproduce the original 4 Å results, retain the five recall floors
and keep the historical controls outside the primary denominator.
Supply a portable replay, coordinate verification and regression tests
including an absent side. Record contact changes and interpretation
limits. These paired comparisons cannot select an optimal cutoff or
establish functional effects.

## Outcome

The [comparison](../interface_distance.md) reproduced the 4 Å results.
All eight references retained both sides at all three distances. The
hemoglobin miss persisted. In transthyretin the 75% rule changed the
winner only at 4 Å. At the shorter distance POC-3 and POC-4 recovered
the same four contacts under their respective mappings. At the larger
distance POC-4 hit all six contacts added beyond 4 Å and POC-3 hit two.
The one-hit rule and the 25% and 50% floors selected the same pockets
within each distance in the four primary families.

The [receipt](../validation/interface_distance_execution.json)
records the coordinate and offline checks. The
[regressions](../../tests/test_interface_distance.py) protect the
paired outcomes, mapping and rank distinctions, contact attribution
and the unresolved status for a synthetic missing side. Keep the
previous interface default. The partial-occupancy ligand pose limits
how far the transthyretin result can be generalized.
