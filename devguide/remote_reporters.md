# Can a distant reporter distinguish an explicit ligand?

**Three pairs pass the spatial and mechanical tests. None can reach
the required gain.** In HiSiaP and SBD2, adding a mobile ligand
reduces the projected variance at these pairs more than at the median
matched control. Reinforcing existing receptor contacts predicts almost
the same widths. Even a measurement exactly equal to the mobile-ligand
prediction could not distinguish the models at the specified margin.

This [study](https://git.uibcdf.org/MolI/allomt/issues/50) follows
the [SthK exclusions](sthk.md). It uses all four HiSiaP and both
SBD2 reporters in Supplementary Table 1 of
[Peter et al. (2022)](https://doi.org/10.1038/s41467-022-31945-6).
We inspected assay metadata and preliminary clearances, then
[recorded the comparison](validation/remote_reporters_protocol.json)
before computing the responses. Experimental values and the direction
of change remained masked.

## Which pairs are remote?

Use PDB author numbers for the unlabelled anchors. Check observed
heavy-atom contacts within 4.5 Å and direct springs from either Cα
to any ligand heavy atom in both coordinate alternatives. The table
gives the shortest Cα distances in Å. Ranges span the alternatives.

| Protein | Pair | First site | Second site | Decision |
| --- | --- | ---: | ---: | --- |
| HiSiaP | 58–134 | 18.07–18.15 | 20.04 | Retain |
| HiSiaP | 55–175 | 13.53 | 13.43 | Both sites directly connected at 14 Å |
| HiSiaP | 112–175 | 20.61 | 13.43 | Direct at 175 at 14 Å |
| HiSiaP | 175–228 | 13.43 | 26.88 | Direct at 175 at 14 Å |
| SBD2 | 319–392 | 18.50 | 19.15–19.16 | Retain for isolated-chain sensitivity |
| SBD2 | 369–451 | 18.81 | 19.60–19.63 | Retain for isolated-chain sensitivity |

For **HiSiaP**, compare [2CEY](https://www.rcsb.org/structure/2CEY)
and [3B50](https://www.rcsb.org/structure/3B50) at residues 1–306
of chain A. Keep the 21 heavy atoms of Neu5Ac (SLB 311) for the
intervention. Omit the expression tail and zinc ions from the model.

For **SBD2**, [4KR5](https://www.rcsb.org/structure/4KR5) assigns
the unoccupied structure as a dimer. [4KQP](https://www.rcsb.org/structure/4KQP)
assigns the complex as a monomer. The calculations isolate each chain.
Chain B of 4KR5 covers 255–484. Chain A ends at 481. Compare both
chains to 4KQP on 255–481 as well. Treat the ten heavy atoms of
GLN 501 as the ligand, including its Cα. Exclude expression residues,
ions and buffer molecules. These comparisons cannot resolve assembly
effects or establish identity with the solution samples.

## What the model predicts

Use the [MBP comparison](mbp_probe.md) at both cutoffs. Model A uses
unoccupied coordinates. B uses the occupied receptor alone. I distributes
the total cross-spring weight over existing edges within the receptor
footprint. C adds the mobile ligand to B. For each retained reporter
choose ten ordered pairs with disjoint endpoints matched on separation
and both ligand clearances. The [observations](validation/remote_reporters_mechanics.json)
retain the full lists and descriptors. Exclude all labelled positions
and their four neighbours on either side. Hold the controls fixed across
cutoffs, coordinates and weights.

The first two percentages are the decrease in projected variance from
B to C and its median across controls. The remaining columns give
predicted bound-to-free width ratios for unit cross weight and backbone
fraction one, using the square root of the variance ratio relative to A.
Each primary comparison uses the first complete coordinate map and
alternative A in both states.

| Pair | Cutoff (Å) | Reporter | Median | B | I | C |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 58–134 | 12 | 7.16% | 4.69% | 0.91632 | 0.88735 | 0.88291 |
| 58–134 | 14 | 5.61% | 2.78% | 0.94617 | 0.92508 | 0.91923 |
| 319–392 | 12 | 4.54% | 1.48% | 0.69774 | 0.67764 | 0.68172 |
| 319–392 | 14 | 3.23% | 0.92% | 0.81146 | 0.79440 | 0.79824 |
| 369–451 | 12 | 5.88% | 2.48% | 0.81702 | 0.79141 | 0.79263 |
| 369–451 | 14 | 4.61% | 1.79% | 0.86506 | 0.84669 | 0.84487 |

The reference matters for the predicted width. At 12 Å and
location A, the 319–392 prediction changes from 0.68172 to 0.62832
when both models stop at residue 481. Switching the unoccupied
reference from chain B to chain A over that same span gives 0.53814.
By contrast, for a fixed occupied map the fractional variance drop
from B to C is independent of the unoccupied reference.

## Could any observation pass?

The [decision rule](validation/remote_reporters_protocol.json)
requires an absolute log error at most `log(1.10)` and an improvement
of at least `log(1.02)` against each of B, I and unchanged width.
For example, for 58–134 at 12 Å, the separation of I and C is only
`log(1.00504)`. By the triangle inequality the reduction in absolute
log error cannot exceed that separation for any observation.

For the general case, let `y` be a possible log observation, `c`
the log prediction and `b` a log baseline. Set `g = log(1.02)`.
Start with the allowed error interval around `c`. When
`abs(b - c) < g`, the allowed set is empty. Otherwise each
baseline above `c` imposes `y <= (b + c - g) / 2`. Each baseline
below `c` imposes `y >= (b + c + g) / 2`. Intersect the constraints
from both cutoffs because they must explain the same measurement.
The [tests](../tests/test_remote_reporters.py) include a case in
which each cutoff passes separately and their intervals are disjoint.

The bound against I alone also covers **any shared backbone fraction**
between zero and one under the independent additive noise assumption.
Let `vC` and `vI` be variances relative to A and `f` that fraction.
The squared ratio of the two predicted widths is

```text
(1 - f + f vC) / (1 - f + f vI)
```

Its derivative has the sign of `vC - vI`. At zero the ratio is one.
The largest absolute log separation is therefore attained at one.
At that endpoint the unoccupied variance cancels. Across both cutoffs
and all coordinate alternatives the maximum gain factors against I
at unit cross weight are 1.00641, 1.00605 and 1.00215 in the order
of the three retained pairs above. This bound assumes common noise
in both states. [Correlated motion](mbp_covariance.md) needs a
different argument.

We crossed the two deposited location choices independently between
states, retaining atoms with a single location. These are sensitivity
checks. They give eight comparisons for HiSiaP and 24 for each SBD2
reporter across the three reference maps and both cutoffs. All 56
pass the median test and fail the gain test. The result also holds
at cross weights 0.5 and 2 with fraction one, and at fractions 0.5
and 0.25 with unit weight. These 280 calculations share inputs.

## What remains open

[Supplementary Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9338047/#MOESM1)
reports the spread of raw FRET efficiencies and a photon noise estimate.
Table 6 reports variation across three distance estimates. Neither
supplies the within-condition standard deviation of probe distances.
The DEER measurements describe spin labels at 50 K and involve
regularized distributions. A future comparison would need to specify
a width estimator and its sensitivity to regularization and freezing.
We did not read curves, fit probes or score experimental agreement.

For the next study, first ask whether *any* remote positions on
these structures could distinguish the two mechanical predictions
at both cutoffs. This can be checked from B, I and C without opening
another measurement. Keep the six decisions here fixed.

## Reproduction

The [portable replay](../examples/forecast_remote_reporters.py)
uses the standard library. The second invocation verifies all four
PDB inputs through the [MolSysSuite calculation](../examples/_remote_reporters.py).
See the [execution receipt](validation/remote_reporters_execution.json)
for provider revisions and the [shared data guide](shared_development_data.md)
for paths. Neither command reads the publication.

```bash
work=$(mktemp -d)
python -B -S examples/forecast_remote_reporters.py "$work/report.json"
python -B examples/forecast_remote_reporters.py "$work/checked.json" \
    --structures /fast_data_2/MolI/allomt/local_data/structures
cmp "$work/report.json" "$work/checked.json"
```
