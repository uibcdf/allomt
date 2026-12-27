# Does the bound protein conformation change interface recovery?

**At 4 Å every complete single-residue alternative preserved the
switch from POC-3 to POC-4** when the required recall rose from
one hit per side to 75%. This held across all four tafamidis positions.
At the other distances, a change in Ser117 selected a smaller pocket
and a change in Met13 produced an exact tie.

[AlloMT #42](https://git.uibcdf.org/MolI/allomt/issues/42) ·
[Plan fixed before measuring alternate contacts](https://git.uibcdf.org/MolI/allomt/src/commit/894997a1ac149c2039aaf808092e5b7cd37d887e/devguide/pending_proposals/ttr_protein_alternates.md) ·
[Protocol](validation/ttr_protein_alternates_protocol.json) ·
[Distance inventory](validation/ttr_protein_alternates_distances.json) ·
[Execution receipt](validation/ttr_protein_alternates_execution.json)

## Which results changed?

We held the 30 [1F41](https://www.rcsb.org/structure/1F41) pockets and
their geometry ranks fixed. For each of the four
[tafamidis positions](tafamidis_poses.md), we changed one residue in
bound [3TCT](https://www.rcsb.org/structure/3TCT) and its symmetry copy
together. Each distance has 96 comparisons with the original protein
coordinates, from 24 complete changes and four ligand positions.
These are paired sensitivity checks within one family. Every reference
resolved.

| Distance | Changed contact sets | Original best rank with one hit | Effect of the protein change |
| --- | ---: | ---: | --- |
| 3.5 Å | 2/96 | 3 | Ser117 on chain B moved both D positions to rank 25 at all five recall floors. |
| 4.0 Å | 0/96 | 3 | Rank 3 through 50%, rank 4 at 75%, no match at full recall. |
| 4.5 Å | 4/96 | 4 | Met13 on chain A tied ranks 3 and 4 for both C positions through 50%. Met13 on B changed the contacts in D and kept rank 4. |

Here A and B name protein chains. C and D identify ligand environments.
Alternate location labels in the following sections refer to the protein.
The [existing rule](subunit_recall.md#set-the-criterion) filters before
maximizing Jaccard and retains all ties. The lowest available rank
among the tied winners determines the top-three outcome.

### Ser117 leaves a two-residue reference at 3.5 Å

On chain B the primary location of Ser117 was B. Selecting D moves
the two nearest distances for ligand position D_A from 3.406 and
3.446 Å to 3.556 and 3.513 Å. Both Ser117 contacts leave the reference.
Leu17 on B and Ala108 on B-2 remain. D_B gives the exchanged result.
One mapped residue on each side makes the five recall rules equivalent.

| Pocket | Groups | Jaccard before | Jaccard after |
| --- | ---: | ---: | ---: |
| POC-3 | 12 | 4/12 | 2/12 |
| POC-4 | 22 | 4/22 | 2/22 |
| POC-25 | 6 | 2/8 | 2/6 |

All three pockets cover the two remaining groups under their respective
maps. The smaller union gives POC-25 the highest score. Its original
geometry rank is 25. This is a ranking miss with a resolved interface.

### Met13 creates a tie at 4.5 Å

On chain A the primary Met13 location was A. Selecting B moves the
nearest Met13 contact for position C_A from 4.007 to 7.155 Å. Its
symmetry copy gives the corresponding loss in C_B. The reference
shrinks from 19 to 18 groups.

| Pocket | Jaccard before | Jaccard after | Recall by side after the change in C_A |
| --- | ---: | ---: | ---: |
| POC-3 | 12/19 | 12/18 | 6/10 and 6/8 |
| POC-4 | 17/24 | 16/24 | 9/10 and 7/8 |

Both scores are exactly 2/3. The top-three result changes from a miss
to a recovery through the 50% rule because POC-3 joins the winners.
At 75% only POC-4 qualifies. **The tie crosses the rank cutoff** and
should remain visible when reporting this recovery. In D, changing
Met13 on B leaves POC-4 ahead by 14/24 versus 10/18. Consequently
the rank-three to rank-four switch at 4.5 Å occurs only in C under
the chain A change. The predeclared condition requires all four positions.

## How the alternatives were checked

- The assembly has 256 variable protein heavy-atom sites across 23
  source residues and their copies. MolSysMT atom IDs identify the
  primary location. We checked every residue with alternatives,
  including groups outside the original contact sets. Of those 23
  residues, only Met13 and Ser117 came within 4.5 Å of tafamidis
  under any complete location. No change added a new reference group.
- A complete label must cover every variable heavy atom of its residue.
  Shared atoms stay in place. In Ser117 on A, locations A and D are
  complete. Label B lacks CA and label C lacks CB and OG. The inventory
  records distances for the available atoms of those two partial
  labels. Neither enters recovery scoring. The two complete alternatives
  to primary B on chain B are A and D.
- We used frame zero, heavy atoms, no periodic images and the
  [original chain maps](validation/subunit_recall_protocol.json).
  MolSysMT resolved each selection with its assembly copy. We checked
  the selected coordinates, symmetry operation, unchanged atoms and
  restoration before continuing. Distances are in angstroms. Storing
  six decimal places preserved all three threshold comparisons.
- A second readback used the equivalent ligand copies in reverse
  substitution order. Whole-protein contact queries reproduced all
  288 reference sets. The [receipt](validation/ttr_protein_alternates_execution.json)
  records the unit and arithmetic checks.

These comparisons isolate single-residue changes in the bound
reference. Neither label agreement nor occupancy establishes coupling
between residues or with tafamidis. We did not combine protein changes
or redetect pockets. The evidence concerns structural localization.
It cannot establish populations, binding affinity or functional effects.
The [wwPDB terms](https://www.wwpdb.org/about/usage-policies) apply
to the source structures.

## Reproduce

Run the [offline example](../examples/replay_ttr_protein_alternates.py)
from the checkout. It checks the digest of the original ligand report.

```bash
work=$(mktemp -d)
PYTHONPATH=src python -B -S examples/replay_ttr_protein_alternates.py "$work/protein.json"
sha256sum "$work/protein.json"
```

The report contains `summary`, the original `primary` results and all
24 `alternatives`. Each `changes` list contains only the ligand positions
and distances with changed contacts. An omitted pair uses its exact
primary result. Inspect `result.rules` for ties and `versus_primary`
for changes in rank, outcome and qualifying pocket count.
`excluded_partial_labels` gives the missing atom names.

To check the coordinates, use the recorded development environment and
the [shared structures](shared_development_data.md) or local copies
of the two pinned assembly files.

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python -B examples/replay_ttr_protein_alternates.py "$work/verified.json" \
    --structures /fast_data_2/MolI/allomt/local_data/structures
cmp "$work/protein.json" "$work/verified.json"
```

Choose new output paths and remove temporary reports after inspection.
