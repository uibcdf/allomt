# Motion networks and local stiffness in PDZ2

[AlloMT #71](https://git.uibcdf.org/MolI/allomt/issues/71) ·
[Motion networks](../src/allomt/motion_network.py) ·
[Analytical tests](../tests/test_motion_network.py) ·
[PDZ2 tests](../tests/test_pdz2_motion.py) ·
[Evidence](validation/pdz2_motion/)

The Lys38–Lys72 Cα displacement correlation decreases on average
with peptide in both starting families. Yet the lysines remain in
different communities in all 20 maps. The elastic model also disagrees
with the sign of the observed correlation in 30 of 40 runs. The three
measures answer different questions.

## Test cases

| Question | Input and control | Observation to check |
| --- | --- | --- |
| Can opposing motions hide a contact? | Two traces with unequal lengths, atom order and fluctuation amplitudes | Exact cancellation in the signed mean. The edge still belongs to the contact graph. |
| Does the fit drive the MD result? | Superpose all 96 Cα atoms, then leave out Val9 and both lysines from the fit | Compare the full-run contrasts. Check the signs of the individual runs as well. |
| Does a static elastic model follow the MD contrast? | Unit-spring GNM on two fixed frames per run at two cutoffs | Compare signed shifts separately by starting family, offset and cutoff. |
| Does the response to local stiffness depend on the condition? | Halve or double springs incident on Val9. Double every spring as a control. | Distinguish the within-snapshot change from its difference between conditions. |
| Does a changed community require a changed contact? | Keep the same contacts in all four systems and replace the signed weights by unit weights in a control | The control cannot change across conditions at fixed cutoff and tie order. Compare both orders and both cutoffs. |

## Build a motion network

The public `build_motion_network` operation supplies a
`CommunicationModel` for [routes](../src/allomt/communication.py) or
[violin communities](violin_communities.md). For each aligned run, supply
a separate `MotionRun` with its label, frame count, ordered reference atom
indices, a relative covariance matrix and contact counts. Center **within**
each run. A shift in the mean coordinates between runs must not contribute
to within-run motion.

For nodes *i* and *j* the matrix entry is the average dot product of
their displacements divided by the total mean squared displacement of
all nodes. This dimensionless matrix has unit trace. Following
[Ichiye and Karplus](https://doi.org/10.1002/prot.340110305), divide the entry
by the geometric mean of its two diagonal entries to obtain the signed
displacement correlation. The common scale cancels.

For contact support, form each run's exact fraction of contacting frames,
including a zero for every run in which the pair never contacted. Round
their equally weighted mean once to a float. An edge qualifies when that
reported value equals or exceeds the specified threshold.
[Threshold control and replay](decision_boundaries.md#contact-frequency)

### Cancellation control

```python
import allomt

reference = allomt.ReceptorContext("two aligned traces", "domain", (0, 1))
runs = [
    allomt.MotionRun("short", 2, (0, 1), ((0.5, 0.25), (0.25, 0.5)), {(0, 1): 2}),
    allomt.MotionRun("long", 10, (1, 0), ((0.5, -0.25), (-0.25, 0.5)), {(1, 0): 5}),
]
result = allomt.build_motion_network(
    runs,
    reference=reference,
    min_contact_fraction=0.75,
    provenance="two synthetic runs with the same contact criterion",
)
assert result.contact_fractions[0, 1] == 0.75
assert result.model.contacts == ((0, 1),)
assert result.model.correlations[0][1] == 0
```

The short run has correlation +0.5 and the long run −0.5. Equal run
weights retain the contact exactly at the inclusive threshold. The
weighted violin graph drops this zero-strength edge. Losing reachability
differs from separating nodes within a connected graph.

Use one common preparation and contact rule. Each run must have at least
two frames, a unique label and the same set of nodes. Contact keys are
unordered pairs of reference atom indices. Omission means zero contacts
over a fully observed run. The output matrices use the first run's order.
The operation rejects repeated pairs, incompatible axes, nonfinite moments,
a wrong trace, nonpositive variances, asymmetry or impossible pairwise
magnitudes. The supplier remains responsible for a physically valid
covariance and complete observation of the nodes. These checks do not
prove positive semidefiniteness or independent sampling.

## Common molecular panel

Use the [verified trajectories](pdz2_sampling.md) of human hPTP1E PDZ2.
Each combination of starting family (crystal or NMR) and condition
(free or peptide) has ten runs. The [reader](../examples/_pdz2_trajectory.py)
checks the input hashes, topology, time resets, units, coordinate integrity
and duplicate runs. Keep all 1,800 frames per run. No new simulation
or frame thinning is needed. Run numbers indicate order within a file.
They do not pair free and peptide simulations.

Use one Cα node per receptor residue. The peptide can affect the
sampled conformations but contributes no nodes or springs. Projected
atom and group indices equal the residue number minus one. Val9, Lys38
and Lys72 map to 8, 37 and 71. The edge and pair tables use one-based
residue numbers.

For each starting family report the **peptide mean minus the free mean**.
Give each run equal weight. The [contrast table](validation/pdz2_motion/contrasts.csv)
also gives the minimum and maximum over the 100 ways of omitting one
run from each arm independently. This is a sensitivity check. There
are no confidence intervals or estimates of independent sample size.

### Signed motion in the trajectories

The [measurement](../examples/measure_pdz2_motion.py) uses MolSysMT to
superpose each frame on [7QCX model 1](https://doi.org/10.2210/pdb7QCX/pdb)
by least RMSD. This shared fit reference is distinct from the four
starting structures. Use all 96 nodes. Compute the positional covariance
from all 288 principal components. Divide each eigenvalue in Å² by their
sum and add the x–x, y–y and z–z blocks of the reconstructed matrix.
The live test checks this result against direct products of centered
displacements to absolute tolerance 10⁻¹⁰ on the first free crystal run.

Repeat the fit without the three selected residues. Measure both lysines
again. For this control and the two separately centered 900-frame halves
of the primary fit, only the two reporter atoms enter the covariance
after superposition. The full-run correlation need not equal the mean
of the two half correlations.

| Start | Free | Peptide | Difference | First half | Second half | Fit without three residues | Omission range for primary fit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Crystal | +0.080975 | −0.008762 | −0.089737 | −0.068586 | −0.088379 | −0.086040 | −0.113202 to −0.050115 |
| NMR | +0.186918 | +0.125862 | −0.061056 | −0.070096 | −0.094406 | −0.058627 | −0.132113 to +0.000534 |

The last five columns compare conditions. In the [individual runs](validation/pdz2_motion/motion.csv),
30 full-run correlations are positive. Fourteen change sign between
halves. Only free crystal run 10 changes sign under the alternative fit.
Only one omission reverses a primary contrast, removing NMR free run 1
and peptide run 5. Both passed the sampling checks and remain in the analysis.

### Elastic predictions and local stiffness

Use the earlier of the two central frames of each half, zero-based
offsets 449 and 1349. These offsets and the cutoffs were specified in
[#71](https://git.uibcdf.org/MolI/allomt/issues/71) before measurement.
For each frame and cutoff, ElastNetMT solves the scalar Gaussian network
model (GNM) with all positive modes. Use unit springs, uniform doubling
and two [local interventions](conformer_stiffness.md#pdz2-reporters)
that halve or double existing springs incident on Val9. These four
evaluations per geometry and cutoff give 640 solves.

The [snapshot table](validation/pdz2_motion/stiffness.csv) gives the
original and perturbed signed correlation and their difference
*R = perturbed − original*. It repeats the baseline for the two factors.
Each reporter lies outside the endpoints of all modified springs
and the two lysines have no direct spring in any panel. Uniform doubling
preserved normalized correlations within 10⁻¹⁰.

Average the two snapshots within a run before comparing conditions.
The early and late columns below use one offset each. The last two
columns compare mean *R* between conditions. They measure how the
**sensitivity to Val9** changes, a separate quantity from the change
in the baseline GNM correlation.

| Start | Cutoff | GNM difference | Early | Late | Difference in R ×0.5 | Difference in R ×2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Crystal | 7 Å | −0.003798 | +0.003338 | −0.010934 | −0.000173 | +0.000232 |
| Crystal | 8 Å | −0.006807 | −0.005403 | −0.008212 | −0.000103 | +0.000147 |
| NMR | 7 Å | +0.013461 | +0.018109 | +0.008812 | −0.000047 | +0.000065 |
| NMR | 8 Å | −0.005439 | +0.003483 | −0.014361 | −0.000061 | +0.000103 |

All 40 baseline run means are negative at each cutoff. Three of four
condition differences have the same sign as in MD. That apparent
agreement conceals the sign disagreement in most individual runs.
Two snapshots per run offer limited coverage of the conformations
available to a static model.

For the same 80 frames, changing the cutoff reverses the sign of *R*
42 times for halving and 30 times for doubling. Every absolute response
is below 0.00149. As an exploratory check, requiring both magnitudes to
exceed 0.0001 leaves 15 and 10 reversals respectively. This filter has
no established functional meaning.

## Community changes

For every run count Cα distances at or below the cutoff, including
sequence neighbors. Keep pairs with mean contact fraction at least
0.75 **in each of the four systems**. The [shared edges](validation/pdz2_motion/edges.csv)
include the minimum of the four means and each system's average signed
correlation over its ten runs. Use all frames for correlations, even
when a pair is out of contact. The 281 edges at 7 Å are a subset of
the 361 at 8 Å. Other pairs have no weights in this table.

Apply the [violin comparison](violin_communities.md#how-the-maps-are-computed)
to the magnitude of each signed mean. This order lets opposing
correlations cancel. Use the coarsest maximum-modularity partition
along each Girvan–Newman hierarchy. Cross both cutoffs with first
and last removal among tied edges. For each combination compare four
weighted maps and one shared unit-contact map. The contact control
must stay constant across conditions by construction. It checks the
implementation and excludes changes in edge support as an explanation
here. It cannot tell us what an unrestricted graph would do.

All [20 maps](validation/pdz2_motion/partitions.csv) start connected.
The selected communities always place Lys38 and Lys72 apart. Each
membership field gives 96 local labels in residue order. Compare whether
pairs share a label **within** a map. Labels have no identity across maps.

For every one of the 4,560 pairs compare free and peptide maps at
matched settings. [Consensus](validation/pdz2_motion/consensus.csv)
requires all four comparisons to agree for a unanimous change.
Intermittent means a change in one direction at only some settings.
Opposed means both directions occur. There are no incomplete pairs.

| Start | Joined | Separated | Unchanged | Intermittent | Opposed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Crystal | 53 | 23 | 3,786 | 685 | 13 |
| NMR | 24 | 9 | 4,057 | 444 | 26 |

Of the [102 pairs with a unanimous change in at least one family](validation/pdz2_motion/unanimous.csv),
seven change unanimously in both. **All seven reverse direction.**
Arg57 separates from residues 1–6 and 90 with crystal starts and
joins them with NMR starts. This exploratory observation shares a
single residue across pairs. It gives no independent evidence for
prioritizing Arg57. The four settings assess parameter sensitivity
of aggregate maps. Stability across runs remains untested.

## Reproduce

From the repository root, regenerate the signed differences using only
Python's standard library. The [summary](../examples/summarize_pdz2_motion.py)
requires complete, consistent panels. The negative controls change a
snapshot offset, reporter contact or proximity to modified springs,
the spring count, the baseline or the signed difference. Each corrupted
table must fail before it produces any contrast.

```bash
tables=devguide/validation/pdz2_motion
python -B -S examples/summarize_pdz2_motion.py "$tables" | diff -u "$tables/contrasts.csv" -
```

For the [community replay](../examples/compare_pdz2_motion.py) add
AlloMT and NetworkX. The saved edges suffice. Add Ackredit for
`--bibtex`, which writes a bibliography inside the new output directory.

```bash
export PYTHONPATH="src:examples${PYTHONPATH:+:$PYTHONPATH}"
work=$(mktemp -d)
python -B examples/compare_pdz2_motion.py "$tables/edges.csv" "$work/graphs" --bibtex
for name in partitions consensus unanimous
do
    diff -u "$tables/$name.csv" "$work/graphs/$name.csv"
done
```

For the [full measurement](../examples/measure_pdz2_motion.py) use the
[shared data root](shared_development_data.md) or the same relative
paths under another root. See [download links, SHA-256 values and disk requirements](pdz2_sampling.md#full-trajectory-replay).
Continue in the same shell. The input variables also enable the live
test with nondefault units. It checks both reporter fits, the halves
and the two snapshots from the first run.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
root=/fast_data_2/MolI/allomt/local_data
export ALLOMT_PDZ2_MD="$root/trajectories/pdz2-dryad-3r2280gf2"
export ALLOMT_PDZ2_STRUCTURES="$root/structures"
python -B examples/measure_pdz2_motion.py \
    "$ALLOMT_PDZ2_MD" "$ALLOMT_PDZ2_STRUCTURES" "$work/measured" --bibtex
for name in motion stiffness edges
do
    diff -u "$tables/$name.csv" "$work/measured/$name.csv"
done
python -B -m pytest --receptor=llm tests/test_motion_network.py tests/test_pdz2_motion.py
```

Inspect differences before retiring the scratch directory. Edge weights
retain full precision for replay. Floating-point comparisons and edge
ties can depend on numerical libraries. The tests allow absolute errors
of 2 × 10⁻⁸ on the saved trajectory correlations and 2 × 10⁻⁹ on snapshot
correlations and differences.

### Execution receipt

Two single-thread CPU runs reproduced the four measurement and summary
tables byte for byte. The second measurement took 245.57 s with a peak
RSS of 790,752 KiB. Two graph replays reproduced all three community
tables and their bibliography byte for byte. The second took 77.61 s
with a peak RSS of 81,688 KiB. No GPU was used.

The environment used Python 3.14.10, NumPy 2.5.5, netCDF4 1.7.5,
OpenMM 8.6.1 and NetworkX 3.7. See the [sampling receipt](pdz2_sampling.md#execution-receipt)
for the MolSysMT, PyUnitWizard and Ackredit revisions. We used clean
source exports of that PyUnitWizard revision and
[ElastNetMT 0.3.1 at ef376ef](https://git.uibcdf.org/MolI/elastnetmt/commit/ef376ef07f1d6bdc6edf22191d323d86a8744622).
Consult [scientific credit](scientific_credit.md#pdz2-motion-networks)
for the distinct measurement and replay records.

## Decision

Keep signed reporter motion, local response and community membership
separate. The average MD contrast survives the fit change. Neither
the sign of the elastic contrast nor the direction of community
changes transfers reliably across the tested choices. The [sampling
limits](pdz2_sampling.md#decision-for-method-comparisons) still apply.
These comparisons establish neither equilibrium nor a causal link to
function, mutation effects or binding affinity.

Before ranking methods, estimate how often the same pair changes recur
on held-out runs. Derive contact support on the training runs alone.
Compare fixed and condition-specific contacts and test other fit
selections. For Val9, compare the same response against perturbations
at other sites matched for contact count and distance to the reporters.

The [withheld-run study](pdz2_holdout.md) now tests one disjoint
split with shared and condition-specific contacts and matches one
control residue on each of the 80 snapshots.
