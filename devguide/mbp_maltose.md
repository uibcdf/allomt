# Does explicit maltose improve the interpretation of a distant response?

**Mobile maltose did not pass the comparison.** At the lip of maltose-binding
protein (MBP), the explicit sugar lowered the model variance more than at
matched residue pairs. Its estimate of the change in distribution width
beat both simpler models in only one of four primary comparisons. Even
there, varying the fitted widths by one reported standard error removed
the advantage.

A separate binding experiment shows a strong effect of maltose on
recognition by the MCS2 antibody. Met330 contacts both partners. The
functional effect is measurable, but the binding sites fail the test
for fully separate surfaces.

[AlloMT #44](https://git.uibcdf.org/MolI/allomt/issues/44) ·
[Criteria before mechanical scoring](https://git.uibcdf.org/MolI/allomt/src/commit/47e5b86c9843b143d84d94392509ffd74cf30e69/devguide/pending_proposals/mbp_maltose.md) ·
[Protocol and measurements](validation/mbp_maltose_protocol.json) ·
[Observations](validation/mbp_maltose_observations.json) ·
[Execution receipt](validation/mbp_maltose_execution.json)

## What moves in solution?

[Zagotta et al., Table 1 and Methods](https://elifesciences.org/articles/70236#table1)
report mean distances and distribution widths from time-resolved
transition metal ion FRET at 0 and 10 mM maltose. We inspected those
summaries before selecting the comparison. Each cell with ± reports a
fitted quantity and its standard error across samples. A width is the
standard deviation of a fitted distance distribution. Keep it distinct
from the standard error of that estimate.

| Acd donor and acceptor | Samples, free / bound | Free mean (Å) | Bound mean (Å) | Free width (Å) | Bound width (Å) | Width ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 295 and Cu at His233/His237 | 3 / 4 | 18.3 ± 0.21 | 12.7 ± 0.04 | 2.5 ± 0.54 | 1.3 ± 0.26 | 0.520 |
| 295 and Cu-TETAC at Cys237 | 10 / 7 | 23.7 ± 0.36 | 13.4 ± 0.38 | 6.2 ± 0.47 | 6.5 ± 0.27 | 1.048 |
| 322 and Cu-TETAC at Cys309 | 5 / 4 | 13.6 ± 0.06 | 15.8 ± 0.09 | 5.3 ± 0.22 | 5.5 ± 0.15 | 1.038 |

The lip closes and the back opens. From [1OMP](https://www.rcsb.org/structure/1OMP)
to [1ANF](https://www.rcsb.org/structure/1ANF), the corresponding Cα
distance changes are −7.07 Å for 295–233, −7.59 Å for 295–237 and
+3.50 Å for 322–309. The observed mean shifts have the same directions.
Geometry alone supplies those directions. Adding mobile nodes to 1ANF
leaves its reference distances unchanged.

The width ratios tell a different story. Varying each width by one SEM
gives ranges of 0.342–0.796, 0.934–1.182 and 0.969–1.112 in table order.
Only the dihistidine measurement retains a clear direction in this check.
The ranges carry no confidence level. Both lip constructs contain Y307F
and His233. All three constructs include W340A in the binding site.
The networks retain Trp340 and omit the labels. Represent the single
dihistidine measurement by two separate anchor choices. Neither anchor
locates the copper exactly, and the choices provide no independent replication.

## How much does the mobile sugar add?

ElastNetMT's anisotropic network model (ANM) projects fluctuations onto
the direction of the inter-residue distance in each structure. Let V be
this dimensionless variance with all positive modes. Compare widths as
√(V / V<sub>A</sub>) using the same unit spring scale throughout.

- A uses the 370 Cα nodes of the free receptor in 1OMP.
- B uses the corresponding nodes from 1ANF with maltose removed.
- I adds stiffness to existing B edges whose two ends contact the
  sugar in C. Divide the number of protein–sugar edges equally among
  these edges as extra spring weight.
- C adds all 23 mobile maltose heavy atoms to B with unit springs.

The first three numerical columns are model width ratios. The
dihistidine target is **0.520**. The last two columns give the percentage
decrease in variance from B to C and its median over ten matched pairs.

| Cα pair | Cutoff | Geometry B | Reinforced I | Mobile C | Decrease | Matched median |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 295–233 | 12 Å | 0.6419 | 0.6372 | 0.6376 | 1.349% | 0.218% |
| 295–233 | 14 Å | 0.6534 | 0.6512 | 0.6519 | 0.457% | 0.144% |
| 295–237 | 12 Å | 0.7476 | 0.7415 | 0.7407 | 1.838% | 0.186% |
| 295–237 | 14 Å | 0.6539 | 0.6494 | 0.6503 | 1.095% | 0.169% |

For each row the decrease must exceed the matched median. Also require
a smaller absolute error in log width ratio than B and I across the
experimental range. A comparison of two fixed predictions by absolute
error has a monotone difference in the target, so checking both limits
suffices. All four rows must pass. C improves on B at the point estimate
in every row, and on I only at 295–237 and 12 Å. At the high end of the
experimental range B is closer than C in all four rows.

The same 295–237 prediction disagrees in direction with the lip
Cu-TETAC point estimate. At 322–309 the unit C ratios are 1.0710 and
1.1924 at the two primary cutoffs. Neither comparison passed throughout
its range. Half and double cross weights and the twelve sugar carbon
nodes alone also failed the error criterion. At 15 Å Ser233 connects
directly to the sugar in the network. Withhold a remote decision for
295–233 there, even though no heavy atom contact occurs at 4.5 Å.

Before computing modes, match controls in B on pair distance and each
endpoint's nearest distance to a sugar heavy atom. Require all three
differences within 5 Å. Exclude direct contacts at the largest cutoff
and residues within four positions of any anchor. Rank by summed squared
differences, break ties by residue numbers and keep ten pairs without
reusing endpoints within each set. These medians are descriptive.

## What does an independent binding assay add?

[Rizk et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3077571/)
measured MCS2 binding to MBP by surface plasmon resonance. The reported
Kd changed from 67 nM without maltose to 5 nM with 1 mM maltose, a
13.4-fold preference. Table 1 supplies no uncertainty for this ratio.
Keep this assay separate from the fluorescent constructs and the
reciprocal titration of maltose on labelled MBP in their Table 2.

In [3PGF](https://www.rcsb.org/structure/3PGF), BindingMT finds no
antibody–sugar heavy atom contact at 4, 4.5 or 5 Å. At all three cutoffs
and both alternate-location choices, **Met330** belongs to both contact
sets. Its side chain approaches the sugar and its backbone contacts the
antibody heavy chain. The absence of a direct antibody–sugar contact
therefore misses a shared receptor residue.

At 4.5 Å, 26 observed MBP residues contact the two antibody chains.
Across all 325 Cα pair distances in this set, the root mean square
difference from 3PGF is 1.897 Å in 1OMP and 0.613 Å in 1ANF. The
bound geometry is closer at all three cutoffs. B, I and C have the
same geometry. This observation cannot distinguish them or establish
the mechanism behind the affinity change.

## Reproduce the comparison

The [portable replay](../examples/replay_mbp_maltose.py) needs only the
standard library. From the repository root run

```bash
work=$(mktemp -d)
python -B -S examples/replay_mbp_maltose.py "$work/report.json"
```

With the providers in the receipt and the [shared inputs](shared_development_data.md),
keep the same work directory to check all three PDB files. This takes
several minutes in the recorded development environment.

```bash
structures=/fast_data_2/MolI/allomt/local_data/structures
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
    python -B examples/replay_mbp_maltose.py "$work/checked.json" --structures "$structures"
cmp "$work/report.json" "$work/checked.json"
```

The [coordinate check](../examples/_mbp_maltose.py) uses MolSysMT on
structure zero with PDB author chain IDs. A is MBP. Both glucose groups
in B form one maltose, linked at O4 of group 1 and C1 of group 2.
In 3PGF use H and L for MCS2. Omit additives, solvent and missing atoms.
The 3PGF comparison omits 166–174 and 368–370 from the common map and
excludes the sequence conflict at 367. It uses the antibody only to
identify the epitope. The ANMs use 1OMP and 1ANF exclusively.

Check six rigid modes, the original receptor graph and the added spring
budget. For each mobile model apply equal and opposite unit forces along
each pair. Verify the extension against V and the force balance against
the relaxed receptor operator in reverse node order. Use absolute
tolerance 10⁻⁸. Both commands score the frozen observations after checking
their integrity. The [tests](../tests/test_mbp_maltose.py) include a
positive control, a tie, direct contacts and missing evidence.
