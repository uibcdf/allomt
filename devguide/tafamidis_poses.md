# Does the tafamidis position change the best pocket?

**The same decision held for all four positions in 3TCT.** At 4 Å
requiring 75% mapped recall per side moved the winner from POC-3
to POC-4. The switch disappeared at both other distances. The
difference in Jaccard between the pockets depended on the ligand
environment even when the selected pocket stayed the same.

[AlloMT #40](https://git.uibcdf.org/MolI/allomt/issues/40) ·
[Plan fixed before scoring the additional positions](https://git.uibcdf.org/MolI/allomt/src/commit/b3cc16a583a9728a6b15fbf220f34e85e74464dd/devguide/pending_proposals/tafamidis_poses.md) ·
[Protocol](validation/tafamidis_poses_protocol.json) ·
[Contacts and receptor groups](validation/tafamidis_poses_contacts.json) ·
[Execution receipt](validation/tafamidis_poses_execution.json)

## One family, two environments, four positions

The [earlier comparison](interface_distance.md) used 3MI C 128,
alternate A, in [3TCT](https://www.rcsb.org/structure/3TCT). Its
assembly 1 contains four ligand chain labels with two alternate
locations each. Each ligand record has 20 heavy atoms at occupancy
0.25. We compared atom names and coordinates directly in the assembly
frame with a tolerance of 0.00001 Å per component. No fit was applied.

| Position | Ligand chain and alternate | Coincident copy and alternate | Contacting protein chains | Residues at 3.5, 4 and 4.5 Å |
| --- | --- | --- | --- | --- |
| C_A | C, A | C-2, B | A and A-2 | 4, 13, 19 |
| C_B | C, B | C-2, A | A and A-2 | 4, 13, 19 |
| D_A | D, A | D-2, B | B and B-2 | 4, 15, 17 |
| D_B | D, B | D-2, A | B and B-2 | 4, 15, 17 |

The chain labels are mmCIF label asym IDs. Assembly operator 2 maps
(x, y, z) to (−x, −y, z). It relates C_A to C_B and D_A to D_B.
The coincident records within each row gave identical contacts. For
each pair related by operator 2, exchanging the corresponding protein
chains reproduced the contact sets at all three distances. We scored
the four positions separately. Symmetry explains why results within
each pair agree. They represent a single family and one bound structure.

## Recovery on 30 fixed pockets

The table gives the best original geometry rank among the pockets tied
at the highest qualifying Jaccard. All four positions gave the same
winning pocket IDs, ranks and outcomes in each cell. All references
resolved. A dash means that no single pocket met the criterion.

| Contact distance | One hit per side | 25% | 50% | 75% | 100% |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3.5 Å | 3 | 3 | 3 | 3 | 3 |
| 4.0 Å | 3 | 3 | 3 | 4 | — |
| 4.5 Å | 4 | 4 | 4 | 4 | — |

POC-3 and POC-4 contain 12 and 22 groups respectively in
[1F41](https://www.rcsb.org/structure/1F41). At 4 Å the smaller pocket
wins on Jaccard with the one-hit rule. It fails the 75% criterion
in both environments. The next table uses alternate A in each
environment. Alternate B exchanges the two sides.

| Environment at 4 Å | POC-3 hits | POC-3 Jaccard | POC-4 hits | POC-4 Jaccard | Difference |
| --- | --- | ---: | --- | ---: | ---: |
| C | 5/6 and 5/7 | 10/15 | 5/6 and 6/7 | 11/24 | 0.208 |
| D | 5/7 and 5/8 | 10/17 | 6/7 and 7/8 | 13/24 | 0.047 |

**What narrows the difference?** In environment D the reference
includes Lys15 on both sides and Thr106 on one side. In C it includes
Lys15 on only one side and neither Thr106. POC-4 recovers both extra
contacts. POC-3 misses both. Both pockets miss Thr118 on each side.
At the 25% recall floor, six pockets qualify in D and four in C.

At 3.5 Å both pockets recover all four contacts. At 4.5 Å C includes
Ala109 on both sides while D includes neither. POC-4 wins with 17/24
against 12/19 in C and 15/24 against 10/19 in D. Its original rank
of four misses the top-three endpoint. The rank stays fixed throughout.

## Method and limits

MolSysMT resolved one alternate label for all atoms of each ligand
record. We verified the selected coordinates against the stored
alternate sites and kept all protein coordinates fixed. Contacts use
frame zero, heavy atoms and no periodic images. Each reference uses
one ligand record at a time. The [four chain maps](validation/subunit_recall_protocol.json)
project contacts to the original 1F41 groups. The
[interface rules](subunit_recall.md#set-the-criterion) require at
least 50% mapping coverage globally and per side. The replay keeps
ties and the original geometry ranks. It never combines ligand
contacts across positions.

These measurements isolate the deposited ligand choice. Met13 and
Ser117 also have alternate locations in the 3TCT protein and occur
in the measured contact sets. Their positions were held fixed.
The [protein comparison](ttr_protein_alternates.md) varies one
residue at a time and reports the effects at 3.5 and 4.5 Å.
The occupancy values do not justify probabilistic weighting or
pairing alternate labels between the ligand and protein. This
comparison cannot establish binding affinity, functional effects
or robustness to different structures. The
[wwPDB usage terms](https://www.wwpdb.org/about/usage-policies)
apply to the source data.

## Reproduce

Run the [portable example](../examples/replay_tafamidis_poses.py) from
the checkout. It verifies the previous distance report by digest
and checks C_A at all three distances. The report lists the
threshold decisions in `by_distance` and symmetry comparisons in
`symmetry_checks`. Under `positions`, inspect `positive_overlaps`
and `missed_mapped_groups` for the source residues behind each result.
A changed correspondence alone need not change the winning pocket.

```bash
work=$(mktemp -d)
PYTHONPATH=src python -B -S examples/replay_tafamidis_poses.py "$work/poses.json"
sha256sum "$work/poses.json"
```

For coordinate verification use the provider versions in the
[receipt](validation/tafamidis_poses_execution.json) and the
[shared structures](shared_development_data.md) or local copies of
the two pinned assembly files. This checks all eight records and
the projection to the frozen 1F41 cohort.

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python -B examples/replay_tafamidis_poses.py "$work/verified.json" \
    --structures /fast_data_2/MolI/allomt/local_data/structures
cmp "$work/poses.json" "$work/verified.json"
```

Both commands require a new output path. Remove temporary reports
after inspection.
