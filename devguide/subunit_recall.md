# How much of each subunit must a pocket recover?

**Keep the one-hit rule as the default for interface recovery.**
At 4 Å in four additional families, requiring 25% or 50% of the mapped residues
on each side kept the same winning pockets. A 75% minimum improved one
side in transthyretin but moved the best match from rank three to four.
Full recall left just one family with a match. A stricter rule is useful
when the application specifies a minimum in advance.
The [distance comparison](interface_distance.md) found that the
transthyretin switch occurred only at 4 Å among the three distances tested.

[AlloMT #38](https://git.uibcdf.org/MolI/allomt/issues/38) ·
[Plan fixed before detection](https://git.uibcdf.org/MolI/allomt/src/commit/a1bb89f87a81a671ca058370d01acbdb0f7794c2/devguide/pending_proposals/subunit_recall.md) ·
[Protocol](validation/subunit_recall_protocol.json) ·
[Fixed candidates](validation/subunit_recall_candidates.json) ·
[Execution receipt](validation/subunit_recall_execution.json)

## Set the criterion

By default, [`evaluate_site_recovery`](../src/allomt/site_recovery.py)
evaluates the whole site. Supply [`required_subunits`](interface_site_recovery.md)
to require one pocket to hit every declared subunit under one mapping.
Set `min_subunit_recall` to impose an additional inclusive minimum on
each side. In this example the second pocket reaches that minimum.
Its original geometry rank remains two.

```python
import allomt as am

analysis = am.analyze_candidate_sites(
    {},
    receptor=am.ReceptorContext("example", "A+B", tuple(range(10))),
    sites={"uneven": (0, 1, 2, 3), "balanced": (0, 1, 3, 4, 6)},
    geometry_scores={"uneven": 2.0, "balanced": 1.0},
    functional_atoms=(8,),
    control_regions={"control": (9,)},
)
site = am.ReferenceMapping("direct", "control", 6, tuple(range(6)))
parts = {"direct": {"A": (0, 1, 2), "B": (3, 4, 5)}}
original = am.evaluate_site_recovery(analysis, [site], required_subunits=parts)
strict = am.evaluate_site_recovery(
    analysis, [site], required_subunits=parts, min_subunit_recall=0.5
)
assert original.matched_sites == ("uneven",)
assert strict.matched_sites == ("balanced",)
assert strict.rankings[0].best_rank == 2
assert strict.overlaps[0].covers_all_subunits
assert strict.overlaps[0].weakest_subunit_recall == 1 / 3
assert strict.qualifying_overlaps[0].weakest_subunit_recall == 2 / 3
```

**Mapping coverage** divides mapped positions by expected positions.
A missing group (`None`) stays in this denominator. Apply
`min_reference_coverage` to the whole site and to each subunit. Each
subunit must have a mapped group. If no mapping qualifies, the reference
is unresolved.

**Subunit recall** divides hits by mapped groups on that subunit.
For a minimum of *t* and *n* mapped positions, a pocket needs at least
one hit and at least ⌈*t* × *n*⌉ hits. With two positions the one-hit,
25% and 50% rules coincide. With nine positions those rules require
one, three and five hits respectively. Zero preserves the one-hit rule.
A positive value requires `required_subunits`.

**Selection** uses the maximum positive Jaccard among qualifying pairs
of pocket and mapping. The Jaccard denominator is the union of the
pocket and mapped site. Keep ties and count each pocket once in
`matched_sites`. If every pair fails, a resolved case is `not_detected`.
The original overlaps stay visible. `qualifying_overlaps` includes all
pairs passing both the recall and Jaccard criteria. Summarize each
threshold separately with `summarize_recovery_panel`.

## Four additional families

We held the 50% mapping floor, positive Jaccard, all native TopoMT
`fpocket4` candidates and their geometry ranks fixed. The table gives
the best original rank among the Jaccard winners. A dash means there
was no qualifying pocket. Every reference resolved at every threshold.

| Family | Pockets | Mapped groups by side | One hit | 25% | 50% | 75% | 100% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Tryptophan repressor | 19 | 6 + 6 | 1 | 1 | 1 | 1 | 1 |
| Catabolite activator protein (CAP) | 36 | 15 + 2 | 1 | 1 | 1 | 1 | — |
| Hemoglobin | 45 | 2 + 2 | — | — | — | — | — |
| Transthyretin | 30 | 6 + 7 | 3 | 3 | 3 | 4 | — |
| **Recovered in the top three** | **130** | | **3/4** | **3/4** | **3/4** | **2/4** | **1/4** |

A stricter floor would merit independent follow-up under the plan if it
improved the weakest winning side in at least one family, kept a match
in every family that had one and retained all top-three recoveries.
**None met all three conditions.** The first two floors reduced the
number of qualifying pockets from 14 to 8 and 6 without changing the
winners. We lack negative labels to measure whether this reduced false
positives.

- **Tryptophan repressor** recovered 6/6 on each side with POC-1,
  a 13-group pocket (Jaccard 12/13). **CAP** recovered 14/15 and 2/2
  with POC-1, a 21-group pocket (16/22). Both used the exchanged map.
- **Hemoglobin** had three pockets hitting the reference. POC-20 hit
  both D positions. POC-33 hit one B position and POC-43 hit one D
  position under the direct mapping. Combining separate pockets would
  change the question. Raising the minimum cannot repair this miss.
- **Transthyretin** illustrates the trade-off. POC-3 covered 5/6 and
  5/7 with 12 groups (Jaccard 10/15). At 75%, POC-4 covered 5/6 and
  6/7 with 22 groups (11/24). Its weakest fraction rose from 5/7 to
  5/6. Each winner tied under two correspondences. Each counts once.

### Previously examined controls

In [phosphorylase B](interface_site_recovery.md#results-on-fixed-candidates)
the tied POC-14 and POC-15 covered 2/9 and 7/9 with 20 groups (9/29).
At 25% the winner changed to POC-25 with 3/9 and 4/9, 18 groups (7/29)
and geometry rank 25. The best attainable minimum was 1/3. At 50% no
pocket qualified. GluN2A/GluN1 retained rank one through 50% and lost
its match at 75%. GluA2 and both [TcTIM definitions](site_recovery_references.md)
kept rank one through 100%. These controls contribute zero additional
families to the primary denominator.

## Structural inputs and limits

The [protocol](validation/subunit_recall_protocol.json) records the PDB
assembly 1 files, SHA-256 digests, ligand instances, contacts, number
offsets and chain maps. MolSysMT read frame zero and identified protein
groups within 4 Å of the specified ligand using heavy atoms without
periodic images. Chain identifiers below use mmCIF label asym IDs,
followed by author residue numbers. Each correspondence requires a Cα
with the same residue name at the projected author number. Every contact
mapped. We ran detection on the amino acids of the full listed assembly
of the other structure. Only contacting chains enter subunit recall.

- [3SSW](https://www.rcsb.org/structure/3SSW) and
  [2OZ9](https://www.rcsb.org/structure/2OZ9) use TRP D 1.
  Bound A and A-2 map to receptor A and B in either order.
- [3HIF](https://www.rcsb.org/structure/3HIF) and
  [1G6N](https://www.rcsb.org/structure/1G6N) use cAMP (CMP C 621).
  Subtract 300 from bound chain B numbers before either chain map.
  Matching positions establish residue correspondence across conformations.
- [2HHB](https://www.rcsb.org/structure/2HHB) and
  [1B86](https://www.rcsb.org/structure/1B86) use 2,3-diphosphoglycerate
  (DG2 K 701). Subtract 143, 400 and 543 on B, C and D respectively.
  Exchange entire αβ pairs, preserving α and β identities. The receptor
  file contains hemes and phosphates. The comparison refers to the
  absence of DG2. The detection selection excludes these nonprotein groups.
- [1F41](https://www.rcsb.org/structure/1F41) and
  [3TCT](https://www.rcsb.org/structure/3TCT) use tafamidis (3MI C 128).
  The readback retained alternate A (occupancy 0.25). Use the four
  declared tetramer correspondences. A single partial-occupancy pose
  limits the interpretation of the threshold crossing.

The [wwPDB usage terms](https://www.wwpdb.org/about/usage-policies)
apply to the source data. We selected available structures with mappable
interfaces. Each family contributes one observation. Symmetry copies and
different thresholds on the same structures are dependent comparisons.
This panel measures structural localization and cannot establish a
general accuracy gain, binding affinity or functional modulation.

## Reproduce

Run the [offline replay](../examples/replay_subunit_recall.py) from the
repository root. It reads the frozen atom and group indices, projected
positions and ranks. Compare the digest with the
[receipt](validation/subunit_recall_execution.json).

```bash
work=$(mktemp -d)
PYTHONPATH=src python -B -S examples/replay_subunit_recall.py "$work/sites.json"
sha256sum "$work/sites.json"
```

Inspect `cases` and `controls` separately. Join `rules[].winning_pairs`
to `positive_overlaps` by mapping and site ID. Use `hits_by_subunit` and
`mapped_counts` to see the counts behind the fractions. The
`new_cases_only` summaries keep all four families in the denominator.

To verify the four new pairs, use the provider revisions in the receipt
and the [shared structures](shared_development_data.md). On other hosts
download the eight named files from the protocol source. The script
rejects changed inputs, contacts, mappings, memberships or ranks. The
[earlier controls](interface_site_recovery.md#reproduce) have their own
coordinate checks.

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python -B examples/replay_subunit_recall.py "$work/verified.json" \
    --structures /fast_data_2/MolI/allomt/local_data/structures
cmp "$work/sites.json" "$work/verified.json"
```

Use new output paths and remove temporary reports after inspection.
