# PDZ2 tests on withheld simulations

[AlloMT #72](https://git.uibcdf.org/MolI/allomt/issues/72) ·
[Run protocol](pdz2_sampling.md) · [Pooled comparison](pdz2_motion.md) ·
[Evidence tables](validation/pdz2_holdout/) ·
[Analytical tests](../tests/test_violin_consensus.py) ·
[Molecular tests](../tests/test_pdz2_holdout.py)

With frozen contacts, none of the 16 unanimous community changes from
crystal starts recurred unanimously. There were no discovery candidates
from NMR starts. Rebuilding contacts separately yielded one repeat on
the weighted graphs. The relative magnitude of the Val9 response also
depended on the contact cutoff.

## Test cases

| Case | Comparison | What to check |
| --- | --- | --- |
| Six-node control | Replicates A and B, two settings and two edge orders | Eight changes recur for one contrast and all eight reverse for another. A change confined to B cannot enter the discovery denominator. |
| Loss of support | Make one of eight candidate pairs unreachable in B | Seven repeat, one is incomplete. The fraction is 7/8. |
| Contact selection | Change an evaluation occupancy from zero to one | Discovery and frozen contacts stay fixed. The evaluation weights come from the evaluation runs. |
| PDZ2 communities | Withhold five of ten complete runs per system | Compare changes in the same direction, reversals, unstable and missing outcomes on both weighted and unit-contact graphs. |
| Matched perturbations | Change Val9 or a matched residue on the same snapshot | Retain the original Val9 responses. Check the two reporter distances and both degrees before choosing a control. |

## Check replication in a consensus panel

Use the [constructed panel](../examples/assess_violin_consensus.py)
with `PYTHONPATH=src:examples` and NetworkX.

```python
from assess_violin_consensus import controls

panel = controls()
split = dict(discovery=["A"], validation=["B"])
stable = panel.replication("before", "after", **split)
assert len(stable.candidates) == len(stable.repeated) == 8
assert stable.fraction == 1

opposite = panel.replication("replicate sensitive", "opposite", **split)
assert len(opposite.reversed) == 8
assert opposite.fraction == 0

empty = panel.replication("before", "replicate sensitive", **split)
assert not empty.candidates and empty.fraction is None
assert empty.validation.joined
```

[`ViolinConsensus.replication`](../src/allomt/violin_consensus.py)
requires distinct condition labels and two nonempty lists of replicate
names covering the panel exactly once. It keeps every setting and tie
order for a replicate on the same side. The caller supplies the actual
sample identities and ensures upstream selection uses only discovery
data. Names alone cannot establish independent sampling.

The returned `ViolinReplication` preserves the split, conditions, graph
choice and both [consensus classifications](violin_consensus.md#read-a-contrast).
Use `contact_only=True` for the unit-contact baseline. Candidates are
reference atom pairs that unanimously join or separate in discovery.
The same direction in every validation cell counts as repeated. A
unanimous change in the other direction counts as reversed. The
denominator includes candidates lacking validation support. If there
were no candidates, the fraction is undefined. This local comparison
reads existing assignments and registers no additional method credit.

## Molecular design

The [protocol](https://git.uibcdf.org/MolI/allomt/issues/72) fixed the
split and matching rules before this analysis. The [previous study](pdz2_motion.md)
already examined the pooled data. This is an internal stability check.
In each system use runs 1, 3, 5, 7 and 9 for discovery and runs 2, 4, 6,
8 and 10 for evaluation. Each side contains 20 complete runs of 1,800
frames. Run numbers never pair free and peptide runs.

Use the [verified inputs](pdz2_sampling.md#full-trajectory-replay), the
same 96 receptor Cα nodes, fit to 7QCX model 1 and signed within-run
displacement correlations as in [#71](pdz2_motion.md#signed-motion-in-the-trajectories).
The peptide influences the conformations only. The [measurement](../examples/measure_pdz2_holdout.py)
computes each subset's means with equal weights for its five runs.
Residue numbers in the tables start at one. Subtract one to obtain
the projected atom and group indices.

### Contact selection

The [edge table](validation/pdz2_holdout/edges.csv) contains one row
per cutoff and pair reaching 75% mean occupancy in **any** subset
and system. It stores eight occupancies and eight signed weights.
This storage rule cannot remove a discovery contact. Averaging the
two halves restores the 642 pooled shared edges in #71 with their
correlations and minimum occupancies to absolute tolerance 10⁻¹⁴.

- **Frozen** is the primary comparison. Intersect the four discovery
  contact sets at each cutoff. Keep these same edges throughout and
  replace the weights with each subset's own signed correlations,
  including those below the occupancy threshold in evaluation.
- **Local** measures sensitivity to topology. Each subset of each
  system selects contacts anew. The unit-contact graph can now change
  with condition. This changes both the discovery and evaluation rules.

| Cutoff | Frozen edges | Below threshold in at least one evaluation system | New edges common to all evaluation systems |
| --- | ---: | ---: | ---: |
| 7 Å | 287 | 23 | 3 |
| 8 Å | 366 | 22 | 7 |

In the free simulations from NMR starts, 16 frozen edges fall below
the threshold at each cutoff. The lowest evaluation occupancy among
frozen edges is 0.498 at 7 Å and 0.476 at 8 Å. This limits interpretation
of a frozen graph as an actual contact map of every system.

### Community changes

The [comparison](../examples/compare_pdz2_holdout.py) crosses two
cutoffs with first and last tied-edge removal using the
[violin procedure](violin_communities.md#how-the-maps-are-computed).
Each row of [partitions](validation/pdz2_holdout/partitions.csv) lists
96 community assignments in residue order. Compare label equality
within rows. The 128 rows include repeated frozen controls. The
[transfer table](validation/pdz2_holdout/transfer.csv) counts all
4,560 pairs for each contact rule, starting family and graph. Rows
are discovery classes and columns are evaluation classes. The
[pair list](validation/pdz2_holdout/pairs.csv) retains every pair
unanimously changed in either subset plus the lysines and seven Arg57
pairs from #71 for context. They carry no extra weight.

| Contacts | Start | Weights | Candidates | Repeated | Reversed | Unchanged | Intermittent | Opposed | Evaluation only |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Frozen | Crystal | Motion | 16 | 0 | 0 | 15 | 1 | 0 | 94 |
| Frozen | NMR | Motion | 0 | 0 | 0 | 0 | 0 | 0 | 84 |
| Local | Crystal | Motion | 18 | 0 | 0 | 4 | 13 | 1 | 86 |
| Local | NMR | Motion | 134 | 1 | 5 | 49 | 76 | 3 | 47 |
| Local | Crystal | Unit | 39 | 23 | 0 | 1 | 12 | 3 | 16 |
| Local | NMR | Unit | 80 | 37 | 0 | 17 | 23 | 3 | 41 |

The five outcome columns after candidates sum to the discovery count.
All graphs were connected. **Evaluation only** counts additional
unanimous changes among pairs without a unanimous discovery change.
For frozen NMR graphs the replication fraction is undefined. The 84
changes in evaluation illustrate how a different choice of discovery
runs changes the candidate list. The frozen unit controls have zero
candidates by construction and remain unchanged in both subsets.

Gly19 and Arg51 join in both subsets only on the locally selected
motion graphs from NMR starts. On the corresponding unit graphs they
join unanimously in discovery and intermittently in evaluation.
Lys38 and Lys72 remain apart in every partition. None of the seven
pooled Arg57 changes repeats unanimously on the motion graphs.

The local unit graphs have more repeated changes but the pairs share
many residues. The 23 crystal repeats involve just 16 residues and the
37 NMR repeats involve 14. No repeated change has the same direction
in both starting families. Counts compare sensitivity to analysis
choices. They cannot establish the accuracy of either graph.

## Is the Val9 response unusual?

On each [fixed snapshot](pdz2_motion.md#elastic-predictions-and-local-stiffness)
consider all other Cα nodes. Exclude sequence positions within two
residues of Val9 and sites within 8 Å of either reporter. Require
distances to Lys38 and Lys72 within 3 Å of their respective values
at Val9. Require degrees within two contacts of Val9 at both 7 and
8 Å. Count neighbors on the snapshot, including sequence neighbors.

Divide the four signed differences by their respective limits and
sum the four squares. Choose the smallest sum, then the lowest residue
number. This rule uses geometry alone. The [controls](validation/pdz2_holdout/controls.csv)
list Val9 followed by all eligible residues in score order on each
snapshot. Distances are in Å. Use the same winner at both cutoffs
and perturbation strengths. A missing match would leave blank control
and response fields and exclude that frame from the paired summary.

All 80 snapshots have a match, with 3–12 candidates each (median 6).
Offset 449 in the first free crystal run selects Asn16. Both sites
have degrees 7 and 9. Their distances to Lys38 differ by 2.064 Å
and to Lys72 by 0.839 Å. The [response table](validation/pdz2_holdout/responses.csv)
retains each change in signed Lys38–Lys72 correlation after scaling
one site's springs. All 320 Val9 values agree at nine decimal places
with #71. Neither intervention directly touches the reporters.

The [paired summary](validation/pdz2_holdout/matched.csv) averages
snapshots within each run, then weights represented runs equally.
For mean absolute responses take the magnitude before averaging.
Counts refer to matched frames. Larger means a strictly larger absolute
response at Val9. Opposite means the two signed responses have opposite signs.

| Cutoff | Factor | Larger out of 80 | Opposite signs | Mean absolute response at Val9 | Mean absolute response at control |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7 Å | 0.5 | 36 | 32 | 0.000189 | 0.000304 |
| 7 Å | 2 | 37 | 34 | 0.000259 | 0.000396 |
| 8 Å | 0.5 | 63 | 33 | 0.000327 | 0.000160 |
| 8 Å | 2 | 71 | 26 | 0.000549 | 0.000242 |

Only 35 snapshots show a larger response at Val9 under doubling at
both cutoffs. Ile6 is the closest match 37 times. In an exploratory
check excluding those 37 cases, the count under doubling is 13 of 43
at 7 Å and 34 of 43 at 8 Å. The result depends on the cutoff even
outside this frequent match. The matching tolerances allow residual
differences and compare against one site per geometry. They do not
define a null distribution for arbitrary sites.

## Reproduce

The [summary program](../examples/summarize_pdz2_holdout.py) needs
only Python's standard library. It reads the stored transfer counts or
checks the matched control assignments before averaging responses.

```bash
tables=devguide/validation/pdz2_holdout
python -B -S examples/summarize_pdz2_holdout.py "$tables" --communities
python -B -S examples/summarize_pdz2_holdout.py "$tables" | diff -u "$tables/matched.csv" -
```

Rebuild the communities with AlloMT and NetworkX from the saved edges.
Add Ackredit when using `--bibtex`. Output directories must be new.

```bash
export PYTHONPATH="src:examples${PYTHONPATH:+:$PYTHONPATH}"
work=$(mktemp -d)
python -B examples/compare_pdz2_holdout.py "$tables/edges.csv" "$work/graphs" --bibtex
for name in partitions transfer pairs
do
    diff -u "$tables/$name.csv" "$work/graphs/$name.csv"
done
```

For a full replay, use the [shared data location](shared_development_data.md)
or keep the [two verified inputs](pdz2_sampling.md#full-trajectory-replay)
under the same relative paths on another host. The two environment
variables enable tests on real trajectories, including nondefault units.
Continue in the same shell.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
root=/fast_data_2/MolI/allomt/local_data
export ALLOMT_PDZ2_MD="$root/trajectories/pdz2-dryad-3r2280gf2"
export ALLOMT_PDZ2_STRUCTURES="$root/structures"
python -B examples/measure_pdz2_holdout.py \
    "$ALLOMT_PDZ2_MD" "$ALLOMT_PDZ2_STRUCTURES" "$work/measured" --bibtex
for name in edges controls responses
do
    diff -u "$tables/$name.csv" "$work/measured/$name.csv"
done
python -B -m pytest --receptor=llm tests/test_violin_consensus.py tests/test_pdz2_holdout.py
```

Inspect any numerical differences before retiring the temporary directory.
Weights and distances retain floating-point precision. The first-frame
test allows absolute differences of 2 × 10⁻⁹ in distances in Å and in
dimensionless responses. Ties and their resolution can affect partitions.

### Execution receipt

The single-thread CPU measurement processed all 72,000 frames and
80 snapshots in 281.33 s with peak RSS of 792,300 KiB. At each cutoff
each snapshot used the original springs, uniform doubling and two
local factors at each of the two sites. All 960 GNM evaluations
used the [same provider versions and source revisions as #71](pdz2_motion.md#execution-receipt).
The [two Ackredit bibliographies](scientific_credit.md#pdz2-holdout)
separate the coordinate measurement from the graph replay. No new
simulation or GPU was required.
The separate community replay took 494.59 s and peaked at 150,920 KiB
RSS. The tests independently reconstruct the transfer counts from the
stored memberships, without comparing community numbers across rows.

## Decision

Treat the weighted community changes as exploratory. The split is
deterministic, the settings share inputs and each map summarizes five
runs. This analysis cannot establish significance, equilibrium or
a functional effect of Val9. Before prioritizing residues, compare
within-condition variation with the free-to-peptide contrast across
additional balanced splits. Test whether continuous pair correlations
retain more information than a binary community assignment.
