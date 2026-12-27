---
summary: Test alternate protein coordinates around the four 3TCT tafamidis positions.
issue: MolI/allomt#42
status: resolved
opened: 2026-12-26
closed: 2026-12-26
severity: medium
verification: reproduced
area: [site-recovery, validation]
guard: tests/test_ttr_protein_alternates.py
normative: devguide/ttr_protein_alternates.md
blocked_by: []
supersedes: []
---

# Sensitivity to alternate protein coordinates in 3TCT

## Question

[AlloMT #42](https://git.uibcdf.org/MolI/allomt/issues/42) follows
[the tafamidis position comparison](../tafamidis_poses.md). When
varying the bound protein, does raising recall from one hit per side
to 75% still move the winning pocket from rank three to four only
at 4 Å? Met13 and Ser117 occur in the previous contact lists.
A residue outside those lists might enter under a different location.

## Plan fixed before measuring alternative contacts

Use the [protocol](../validation/ttr_protein_alternates_protocol.json).
The atom and label inventory found 23 protein residues before assembly
expansion, 256 variable atom sites across both copies and 24 complete
changes from the #40 coordinates. Use the actual primary atom IDs
from MolSysMT. A label is complete if every variable heavy atom in
the residue has that label. Retain shared atoms. Record incomplete
labels and the atoms they lack. Never fill gaps with a different label,
infer a shared state from ligand and protein labels or weight by occupancy.

Examine all residues with alternate locations. Change one source residue
and its assembly copy together, keeping all other protein coordinates,
the ligand position and the 1F41 candidates fixed. Compare each complete
alternative to the primary residue within each of the four #40 ligand
positions. Measure the nearest heavy-atom distance on each side with
MolSysMT, frame zero and no periodic images. For incomplete labels
inspect the available atoms separately and exclude them from scoring.
Keep all three cutoffs. Substitute only the changed residue pair in the
corresponding reference. Verify the original lists, coordinates and ranks.

Reuse the four chain maps, mapping floor, one-hit rule and four recall
floors from #40. Preserve the two declared sides in each environment.
Count a lost side as unresolved. Keep Jaccard ties and the original
geometry ranks of all 30 pockets. Use one family throughout.

## Endpoints and acceptance

The switch persists for a protein alternative at a distance only if
all four ligand positions resolve and give ranks three and four under
the one-hit and 75% rules respectively. Compare each setting to the
same ligand position in #40. Record changes to contact identity,
qualifying pocket counts, winners, ranks and top-three outcomes.
Separate an unresolved comparison from a miss. Include unchanged
alternatives in the accounting. Retain an offline replay, structural
verification, tests and source identities. These controlled changes do
not establish joint conformer populations, affinity or functional effects.

## Outcome

The [comparison](../ttr_protein_alternates.md) reproduced the switch
across all four positions only at 4 Å for all 24 complete changes.
Six of 288 contact sets changed. At 3.5 Å, Ser117 on B left two
reference residues and POC-25 won in D. At 4.5 Å, Met13 on A gave
an exact tie between POC-3 and POC-4 in C through 50% recall.
The two partial labels for Ser117 on A remain outside scoring.
Keep the default of one hit per required side.

The [tests](../../tests/test_ttr_protein_alternates.py) cover the
inventory, incomplete locations, gains and losses of contacts,
ties and rank decisions. The [receipt](../validation/ttr_protein_alternates_execution.json)
records the offline and structural replays, independent contact and
arithmetic checks and reproduction of the earlier reports.
