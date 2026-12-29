# How much does PDZ2 motion vary within each condition?

[AlloMT #74](https://git.uibcdf.org/MolI/allomt/issues/74) ·
[Analytical tests](../tests/test_pair_variation.py) ·
[Molecular tests](../tests/test_pdz2_contrast.py) ·
[Evidence tables](validation/pdz2_contrast/) ·
[Scientific credit](scientific_credit.md#pair-variation)

Across all 4,560 receptor pairs the mean squared difference in signed
motion is larger between free and peptide samples than within conditions
in all six comparisons. Taking absolute correlations preserves this
ordering. Binary community membership gives the same ordering in 10 of
24 configurations. A consistent whole-map difference can coexist with
a sensitive individual reporter.

## Test cases

| Case | Input | Observation to reproduce |
| --- | --- | --- |
| Sign reversal | Both free samples give +0.5 and both peptide samples give −0.5 | The signed excess is 1 and the magnitude excess is zero. |
| Community controls | A pair always together, then a pair joining in both subsets | Excesses of 0 and 1 respectively. |
| Variation without a condition shift | In each condition the pair is apart in A and together in B | Within 1, between 0.5, products 0 and −1, excess −0.5. |
| Alignment | Reverse a key, reorder the pairs and swap the peptide samples | The mean is invariant. Repeated keys, unequal support and shared run labels invalidate the comparison. |
| Contact selection | A synthetic two-node panel with alternating signs and contacts | At 7 Å the odd subset selects the contact at exactly 75%. The complementary sample supplies its own negative correlation. |
| Continuous and binary PDZ2 maps | Three balanced splits in each starting family | Reproduce the previous frozen contacts, check pooled means and reconstruct binary differences from sets of coassigned pairs. |
| Individual reporter | Enumerate balanced assignments for Lys38–Lys72 and controls with constant and tied values | Count strict decreases, ties and the range of signed differences. |

## Compare four maps

The [operation](../src/allomt/pair_variation.py) needs only AlloMT.
Run this example with `PYTHONPATH=src`.

```python
import allomt

reference = allomt.ReceptorContext("sign control", "CA", (0, 1))
free = [allomt.PairMapSample([run], {(0, 1): 0.5}) for run in ("f1", "f2")]
peptide = [allomt.PairMapSample([run], {(1, 0): -0.5}) for run in ("p1", "p2")]


def compare(observable):
    return allomt.compare_pair_variation(
        free,
        peptide,
        reference=reference,
        observable=observable,
        provenance="one constructed pair, two runs per condition",
    )


signed = compare("signed")
assert signed.n_pairs == 1 and signed.within == 0
assert signed.between == signed.direct == signed.swapped == signed.excess == 1
assert compare("magnitude").excess == 0
```

Supply two maps per condition with the same number of runs per map.
Use distinct run IDs throughout and unordered indices on one reference
atom axis. The caller checks the physical correspondence, independence
of sampling and preparation of the aggregates. Keep only pairs with
observations in every map. An unreachable pair cannot stand in for an
observed separation.

- `signed` uses the supplied signed correlations.
- `magnitude` takes the absolute value of each signed aggregate. The
  input signs remain available in the result.
- `coassignment` takes booleans. For each map separately, test whether
  the two atoms belong to the same selected community. Community numbers
  have meaning only within a map.

### Reading the result

Write *a*, *b* for the free maps and *c*, *d* for the peptide maps.
Angle brackets denote the arithmetic mean over reference pairs. Let
D(x,y) = ⟨(x − y)²⟩. For binary observations D is the fraction of pairs
that change membership.

| Field | Calculation |
| --- | --- |
| `within_before`, `within_after` | D(a,b) and D(c,d) |
| `within` | Mean of the two within-condition differences |
| `between` | Mean of D(a,c), D(a,d), D(b,c) and D(b,d) |
| `direct` | ⟨(c − a)(d − b)⟩ |
| `swapped` | ⟨(d − a)(c − b)⟩ |
| `excess` | Mean of the two products, equal to `between` minus `within` |

The split products adapt the crossvalidated squared Euclidean distance
of [Walther et al., Eq. 8](https://doi.org/10.1016/j.neuroimage.2015.12.012)
and [Diedrichsen et al., Eq. 5](https://doi.org/10.51628/001c.27664).
Each product uses disjoint runs for its two contrasts. Since the
conditions have no natural run pairing we report both products and
average them. A negative result means that the observed variation
within conditions exceeds the cross-condition difference. The sign
of the excess says nothing about the direction of any one correlation.
Scores are dimensionless. Evaluate each representation on its own scale.

## Molecular comparison

The [design](https://git.uibcdf.org/MolI/allomt/issues/74) retained the
[40 verified trajectories](pdz2_sampling.md#full-trajectory-replay),
the [7QCX fit and within-run centering](pdz2_motion.md#signed-motion-in-the-trajectories)
and the [frozen contact rule](pdz2_holdout.md#contact-selection).
Each condition has ten complete runs per starting family, each with
1,800 frames. Give the five runs in each subset equal weight. B takes
the remaining five runs in each system. Every comparison uses the same
96 receptor Cα positions. The peptide contributes no graph nodes.

| Split | A in each system | 7 Å contacts | 8 Å contacts |
| --- | --- | ---: | ---: |
| odd | 1, 3, 5, 7, 9 | 287 | 366 |
| first | 1, 2, 3, 4, 5 | 285 | 375 |
| staggered | 1, 2, 5, 6, 9 | 287 | 378 |

The [motion table](validation/pdz2_contrast/motion.csv.gz) holds three
upper triangles with eight signed means each. Columns `i` and `j` are
one-based residue numbers. Subtract one for projected atom indices.
The first cutoff admitting each contact is blank when neither qualifies.
Admission requires mean occupancy of at least 75% in A in **each** of
the four systems. Use these contacts for both A and B. The odd split
reproduces [#72's saved weights and contacts](validation/pdz2_holdout/edges.csv).
For each system, pooling the two halves recovers the same signed means
across splits to an absolute tolerance of 10⁻¹⁴.

The [new partitions](validation/pdz2_contrast/partitions.csv) contain
64 motion-weighted maps and eight unit-contact controls. Reuse the
[frozen maps from #72](validation/pdz2_holdout/partitions.csv) for the
odd split. Use [both tie orders](violin_communities.md#how-the-maps-are-computed)
at each cutoff. The unit-contact maps are identical across samples and
conditions at fixed split, cutoff and order by construction. Their
excess is always zero. Continuous maps need no tie order.

### Whole-map results

The [84 comparison rows](validation/pdz2_contrast/variation.csv) include
the primary all-pair comparison and a separate check restricted to
contacts. These are the signed all-pair results, rounded to six decimals.

| Start | Split | Within free | Within peptide | Within mean | Between | Excess |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Crystal | odd | 0.002326 | 0.004040 | 0.003183 | 0.005663 | 0.002480 |
| Crystal | first | 0.001355 | 0.003023 | 0.002189 | 0.005166 | 0.002977 |
| Crystal | staggered | 0.002385 | 0.006246 | 0.004315 | 0.006229 | 0.001914 |
| NMR | odd | 0.010135 | 0.007228 | 0.008682 | 0.013963 | 0.005281 |
| NMR | first | 0.008855 | 0.011094 | 0.009974 | 0.014609 | 0.004635 |
| NMR | staggered | 0.012743 | 0.009994 | 0.011368 | 0.015306 | 0.003938 |

Counts below give configurations with positive excess. The last column
requires positive products under **both** pairings. Continuous all-pair
rows occur once per split and start. Contact rows also vary the cutoff.
Every community comparison depends on both cutoff and tie order.

| Pairs | Observable | Crystal | NMR | Both pairings positive across the two families |
| --- | --- | ---: | ---: | ---: |
| All | Signed | 3/3 | 3/3 | 6/6 |
| All | Magnitude | 3/3 | 3/3 | 6/6 |
| All | Coassignment | 3/12 | 7/12 | 6/24 |
| Contacts | Signed | 6/6 | 6/6 | 12/12 |
| Contacts | Magnitude | 6/6 | 6/6 | 12/12 |
| Contacts | Coassignment | 2/12 | 6/12 | 5/24 |

For example, at 8 Å with crystal starts and the first five runs in A,
changing only the tie order moves the all-pair community excess from
−0.015680 to +0.017544. For the odd split at 7 Å and first tie order,
the two products for crystal starts are +0.007018 and −0.001316.
Their positive mean hides the pairing sensitivity.

### Lys38–Lys72

The lysines stay in different communities throughout. Their mean signed
correlation [decreases with peptide](pdz2_motion.md) by 0.089737 for
crystal starts and 0.061056 for NMR starts. To check the sign across
subsets use the [individual values](validation/pdz2_motion/motion.csv)
as integers in units of 10⁻⁹. Choose any five free runs containing run
1 and any five peptide runs independently. The simultaneous complement
only exchanges A with B. This gives 126 × 252 = 31,752 assignments per
starting family. The [reporter table](validation/pdz2_contrast/reporter.csv)
counts strict decreases in both matched comparisons and in all four
crossings. The range covers individual peptide-minus-free differences.

| Start | Both matched | All four | Any tie | Range |
| --- | ---: | ---: | ---: | ---: |
| Crystal | 31,101 | 30,450 (95.9%) | 0 | −0.220324 to +0.040851 |
| NMR | 14,571 | 6,244 (19.7%) | 0 | −0.415527 to +0.293414 |

The assignments reuse the same runs. These percentages describe
sensitivity to the split. They cannot serve as confidence levels.

## Decision

Keep the continuous signed map as the first descriptive comparison
for these data. The magnitude control preserves a whole-map difference.
Community results also depend on topology, edge order and the selected
partition. This comparison cannot isolate the contribution of any one
of those steps. It provides no basis for ranking individual residues.

The three splits overlap, many pairs share residues, and selection of
contacts uses A. These conditions limit any claim of independence or
unbiased estimation. No test here establishes equilibrium, causal
communication, affinity or a functional response. Revisit PDZ2 when
independent measurements can test a specific prediction. The next
[method priority](ROADMAP.md#current-scientific-priorities) explores a
different question about thermodynamic cooperativity.

## Reproduce

From the repository root, run the [comparison](../examples/compare_pdz2_contrast.py)
on the portable tables with Python and the AlloMT source alone. Use a
fresh output directory for each command.

```bash
tables=devguide/validation
work=$(mktemp -d)
PYTHONPATH=src:examples python -B -S examples/compare_pdz2_contrast.py "$tables" "$work/offline"
for name in variation reporter
do
    diff -u "$tables/pdz2_contrast/$name.csv" "$work/offline/$name.csv"
done
```

For [Ackredit records](scientific_credit.md#pair-variation), run with
site packages and `--bibtex`. The [graph program](../examples/partition_pdz2_contrast.py)
requires NetworkX. It recomputes the first and staggered splits. Follow
the [#72 replay](pdz2_holdout.md#reproduce) for the odd split.

```bash
export PYTHONPATH="src:examples${PYTHONPATH:+:$PYTHONPATH}"
python -B examples/compare_pdz2_contrast.py "$tables" "$work/scores" --bibtex
python -B examples/partition_pdz2_contrast.py \
    "$tables/pdz2_contrast/motion.csv.gz" "$work/graphs" --bibtex
diff -u "$tables/pdz2_contrast/partitions.csv" "$work/graphs/partitions.csv"
```

To rebuild the [motion table](../examples/measure_pdz2_contrast.py),
use the [verified inputs](pdz2_sampling.md#full-trajectory-replay)
and [environment for #71](pdz2_motion.md#execution-receipt). The
[shared data root](shared_development_data.md) below can be replaced
by a local copy with the same relative paths. Compare decompressed
CSV text so that gzip implementations may differ.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
root=/fast_data_2/MolI/allomt/local_data
python -B examples/measure_pdz2_contrast.py \
    "$root/trajectories/pdz2-dryad-3r2280gf2" "$root/structures" "$work/measured" --bibtex
gzip -dc "$tables/pdz2_contrast/motion.csv.gz" > "$work/expected.csv"
gzip -dc "$work/measured/motion.csv.gz" | cmp - "$work/expected.csv"
python -B -m pytest --receptor=llm tests/test_pair_variation.py tests/test_pdz2_contrast.py
```

Inspect discrepancies in continuous values before comparing discrete
maps. Rounding near a tie may change the selected community. Preserve
any required evidence before retiring the temporary directory.

### Execution receipt

With the [same versions as #71](pdz2_motion.md#execution-receipt), a
single CPU thread measured 72,000 frames in 198.76 s with peak RSS
of 791,928 KiB. A second execution in 220.19 s with peak RSS of
792,588 KiB reproduced the compressed motion table and its bibliography
byte for byte. Rebuilding the two new graph panels took 341.81 s
and 67,012 KiB. Comparing the saved inputs with Ackredit took 5.09 s
and 52,036 KiB. All three stages used archived inputs. No new
simulation or GPU was required.
