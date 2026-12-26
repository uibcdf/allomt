# Sensitivity to the ligand contact distance

**The hemoglobin miss persisted at 3.5, 4 and 4.5 Å.** For
transthyretin, increasing the minimum recall from one hit to 75%
per side changed the winning pocket **only at 4 Å**. At 3.5 Å the
third pocket won under both rules. At 4.5 Å the fourth did.

[AlloMT #39](https://git.uibcdf.org/MolI/allomt/issues/39) ·
[Plan fixed before measuring the other distances](https://git.uibcdf.org/MolI/allomt/src/commit/7dbf3e3532a18740c7dc0a9912771535c0329f18/devguide/pending_proposals/interface_distance.md) ·
[Protocol](validation/interface_distance_protocol.json) ·
[Contact changes](validation/interface_distance_contacts.json) ·
[Execution receipt](validation/interface_distance_execution.json)

## Four primary families

The table counts families recovered within the original top three
geometry ranks. All four references resolved at each distance. We
kept the same 130 pockets and the five [recall rules](subunit_recall.md).

| Heavy-atom distance | One hit per side | 25% | 50% | 75% | 100% |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3.5 Å | 3/4 | 3/4 | 3/4 | 3/4 | 2/4 |
| 4.0 Å | 3/4 | 3/4 | 3/4 | 2/4 | 1/4 |
| 4.5 Å | 2/4 | 2/4 | 2/4 | 2/4 | 1/4 |

One hit, 25% and 50% selected the same winners at each distance.
The number of qualifying pockets did change. For example, the one-hit
rule admitted 11, 14 and 14 pockets in distance order. The 50% rule
admitted eight, six and six. With no negative labels we cannot
estimate false-positive rates. Keep the one-hit interface default.
Use 4 Å to reproduce the earlier comparison and report which results
depend on that reference definition.

### Why the transthyretin winner changes

The reference for tafamidis in [3TCT](https://www.rcsb.org/structure/3TCT)
grows from four to 13 to 19 residues. POC-3 contains 12 receptor
groups and POC-4 contains 22 in [1F41](https://www.rcsb.org/structure/1F41).
Each cell shows hits over mapped positions on the two sides, followed
by the Jaccard fraction. The final columns give the winning ranks.

| Distance | POC-3 | POC-4 | One hit | 75% |
| --- | --- | --- | ---: | ---: |
| 3.5 Å | 2/2 and 2/2 · 4/12 | 2/2 and 2/2 · 4/22 | 3 | 3 |
| 4.0 Å | 5/6 and 5/7 · 10/15 | 5/6 and 6/7 · 11/24 | 3 | 4 |
| 4.5 Å | 6/11 and 6/8 · 12/19 | 10/11 and 7/8 · 17/24 | 4 | 4 |

- At 3.5 Å both pockets recover every contact. The smaller pocket
  has higher Jaccard.
- At 4 Å the smaller pocket still has higher Jaccard. Its 5/7 on the
  second side falls below 75%. POC-4 includes Lys15 on A-2 under
  the direct map and reaches 6/7 on that side.
- At 4.5 Å POC-4 wins even with one hit per side. It recovers all
  six added contacts under the direct map. POC-3 recovers Ala109
  on both sides under the exchanged A/B map. It misses Met13, Lys15,
  Glu54 and Thr106 on source chain A. Each pocket ties under two
  assembly correspondences. Each counts once.

This study used 3MI C 128, alternate A with occupancy 0.25.
The [follow-up across all four positions](tafamidis_poses.md) found
the same winners even though the difference in Jaccard varied.
The rank change reflects the contact definition and the selected rule.
The detector and ranking stayed fixed.

### Hemoglobin and the other two families

The [1B86](https://www.rcsb.org/structure/1B86) DG2 reference contains
two residues on each β chain at 3.5 and 4 Å. At 4.5 Å His286 on B is
added, mapping to His143 on B or D in
[2HHB](https://www.rcsb.org/structure/2HHB). Its closest heavy-atom
distance is about 4.008 Å. No pocket hits this added group under
either map. POC-20, POC-33 and POC-43 each hit only one side. The
45 candidates contain no single pocket spanning the reference.
A pair of separate pockets would test a different hypothesis.

The tryptophan repressor kept rank one throughout. CAP kept rank one
through 75%. At full recall, CAP had a rank-35 match at 3.5 Å and no
qualifying pocket at either larger distance. Both outcomes count as
misses in the table, with different causes.

## Earlier controls

- In phosphorylase B the 25% rule selected POC-14 and POC-15 at
  3.5 Å, best rank 14. At 4 and 4.5 Å it selected POC-25.
  All three choices missed the top three.
- GluN2A/GluN1 kept rank one through 50% and had no match from 75%
  onward. GluA2 and TcTIM kept rank one under every rule.
- In [1SUX](https://www.rcsb.org/structure/1SUX) Phe75 on A is about
  3.976 Å from BTS. The 3.5 Å contact set coincides with the earlier
  [Q-BioLiP list](site_recovery_references.md) and the two larger
  distances reproduce the ROAD list. This coincidence does not
  establish either database's annotation procedure.

These four controls contributed 165 pockets. Their outcomes stay
outside the four-family denominator.

## Method and limits

The [four-family inputs](subunit_recall.md#structural-inputs-and-limits),
[dimer controls](interface_site_recovery.md#correspondence-and-limits)
and [TcTIM reference](site_recovery_references.md) identify the PDB
files, assemblies, ligand instances and permitted chain correspondences.
The [wwPDB terms](https://www.wwpdb.org/about/usage-policies) apply
to the source structures.

MolSysMT read frame zero and measured bound ligand to protein heavy-atom
contacts without periodic images. A residue enters the reference once
when any atom pair qualifies. We also checked all 24 sets with minimum
pair distances. Numerical distances here describe deposited coordinates.
Rounding was applied only for display.

The replay uses the same original receptor groups, pockets and ranks
at every distance. Loss of every contact on a side present at 4 Å
would make the reference unresolved. An additional contacting side
would have to meet the same requirements. Neither event occurred.
Every contact mapped. We applied the 50% mapping floor, filtered
pockets within each correspondence and retained all ties at the
highest positive Jaccard. Candidate ranks were never recomputed.

The 4 Å results were known when we chose the two questions. Repeated
measurements on the same structures do not add independent families.
The comparison concerns structural localization. It cannot identify
an optimal distance or validate functional effects.

## Reproduce

The [offline replay](../examples/replay_interface_distance.py) uses
only Python and the checkout. It verifies the earlier 4 Å report by
digest and compares every included case against that report.

```bash
work=$(mktemp -d)
PYTHONPATH=src python -B -S examples/replay_interface_distance.py "$work/distances.json"
sha256sum "$work/distances.json"
```

Compare the digest with the [receipt](validation/interface_distance_execution.json).
Inspect `primary_only` for counts and `cases` or `controls` for individual
results. In each `distances` entry, `versus_anchor` compares the noncentral
distances to 4 Å for jointly resolved references. `hits_on_added_contacts`
lists newly included contacts hit since the preceding smaller distance,
by pocket and correspondence. It uses bound chain IDs and author numbers.

For optional verification, use the recorded development environment
and the [shared structures](shared_development_data.md). Other hosts
can use a local directory with the same 16 files and digests. The check
recomputes contacts and verifies the receptor axis and projected groups.
It reuses the [frozen TopoMT cohorts](subunit_recall.md#reproduce).

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python -B examples/replay_interface_distance.py "$work/verified.json" \
    --structures /fast_data_2/MolI/allomt/local_data/structures
cmp "$work/distances.json" "$work/verified.json"
```

Use new output paths and remove temporary reports after inspection.
