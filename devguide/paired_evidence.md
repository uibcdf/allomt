# Paired experimental evidence and shared calibration

This round follows [R20](evidence_calibration.md). The researcher commissioned
ten further milestones. The chosen assays, cutoffs and comparison rules are
study decisions. [Owning issue and frozen protocol](https://git.uibcdf.org/MolI/allomt/issues/98)

| Milestone | Delivered evidence |
| --- | --- |
| 1. Separate H and N shifts | `compare_chesca_nuclear_clusters` computes three complete-linkage cuts and intersects H/N memberships. |
| 2. PKA channel concordance | The concordant assignment panel gives 14 and 12 pairs co-clustered in both nuclei for PKA-C and PKA-JC. |
| 3. Paired likelihood calibration | `calibrate_joint_measurements` estimates pair tables and consistent marginals from complete labelled blocks. |
| 4. Multi-dose LacI panel | A date split retains 8 calibration and 27 reserved construct-date observations at 5, 25 and 1000 µM. |
| 5. Category coverage | `summarize_categorical_outcome_coverage` shows observed, missing and unsupported categories separately. LacI has all three observed categories at 5 µM. |
| 6. Joint versus independent prediction | Nine scores retain construct and dose pair, with both predictions fitted from the same calibration blocks. |
| 7. Adaptive choice on held-out dates | Both plans choose 25 then 5 µM. The second readout increases mean loss on the reserved observations. |
| 8. Simultaneous assembly calibration | `check_shared_two_state_calibration` distinguishes individual fit from simultaneous compatibility across exposures. |
| 9. Provider receiving | Refreshed source and issue observations retain the specific LandscapeMT and PFK gates. |
| 10. Reproduction and credit | Three executable examples, controls and exact source/input and artifact receipts. |

## Independent nuclear channels on the concordant PKA axis

Use the pinned twelve tables and R20's provisional core of 117 assignments.
Compute Pearson correlations separately on H and N, and compare with the control
H + 0.2 N. Apply the 2014 paper's complete-linkage cutoff |r| ≥ 0.95 to all
three channels for this comparison. Intersect the two nuclear cluster
partitions and preserve signed correlations. A constant channel withholds
that pair's co-clustering decision. The operation implements the
separate-nucleus clustering stage of CHESCA-I. The original functional
interpretation requires additional biological evidence.
[Original method](https://doi.org/10.1038/srep07306) ·
[PKA deposit](https://doi.org/10.13020/7DB9-VD97) ·
[Published constructs](https://doi.org/10.1038/s42003-021-01819-6)

| Construct | Fully evaluable pairs | Co-clustered in both nuclei | Combined cut only relative to nuclear intersection | Nuclear intersection only relative to combined cut |
| --- | ---: | ---: | ---: | ---: |
| PKA-C | 6,670 | 14 | 189 | 6 |
| PKA-JC | 6,670 | 12 | 185 | 8 |

All channels have 116 eligible residues. The compression control exhibits
strong combined correlation even when the proton correlation is zero and a
nitrogen profile is constant. The molecular counts depend on cutoff and
cluster partition. They do not identify which individual correlations
reflect function. The two channels share the same conditions, and matched
functional labels and independent shift replicates remain open.

## Paired calibration and LacI reserved dates

A calibration block carries an independently known class and one category per
declared measurement, in that order. Every pair uses the same complete
blocks. Apply a uniform total prior mass across the cells of each joint
table. For axes with K and L categories, the per-cell pseudocount is
mass/(K·L). Marginal pseudocounts therefore remain mass/K and mass/L across
different partners. The resulting one-step measurements and pair likelihoods
can be passed directly to the existing planners. A product of the same
marginals supplies a dependence control. The model estimates only pairwise
tables and assumes first-readout observation leaves the second measurement
model unchanged. [Original categorical predictive rule](https://doi.org/10.1093/mind/XLI.164.409)

The new test uses WT, Q21A and Y20I from the pinned Chure et al. table, with
operator O2 and 260 repressors. Compute the difference between each of the
5, 25 and 1000 µM IPTG means and its own zero-dose mean on the same date.
Label by the fixed ±0.02 fold-change band. All selected dates have complete
dose coverage. The 2018-02-01 cutoff leaves 4/2/2 WT/Q21A/Y20I construct-date
observations for calibration and 17/6/4 for verification. These represent
four distinct calendar dates in calibration and 22 in verification. Across
constructs, a date can be shared. At 5 µM the 27 reserved construct-date
observations include 2 decreased, 8 within-margin and 17 increased responses.
Both higher doses cover only the increased category. Fit nine total
pseudocounts per 3×3 table, one per cell.
[Original experiment](https://doi.org/10.1073/pnas.1907869116) ·
[Data source](https://doi.org/10.5281/zenodo.2721798)

The verifier reuses R20's Brier and logarithmic losses. Category diagnostics
preserve calibration and observed counts, conditional scores and possible
zero-support blocks. Empty categories do not enter an overall conditional
mean. For 5/25 µM the joint-versus-product log losses in bits are 2.608/2.433
for WT, 2.139/2.398 for Q21A and 2.459/2.597 for Y20I. The 5/1000 pair
gives the same scores on this panel. For 25/1000, all reserved observations
are increased at both doses. The joint likelihood assigns more mass to that
cell in each class. The paired model wins some comparisons and loses others.
The combination of a small dated panel and smoothing choices limits inference
about dependence beyond these observations.

With equal construct priors and a budget of two readout slots, both dependent
and product-marginal plans choose 25 µM and then 5 µM in every observed branch.
The first readout alone yields mean true-label log loss of 1.517 bits. Adding
the second gives 1.632 bits for the joint plan and 1.558 for the product plan.
These displayed means describe 27 construct-date observations. Keep per-class
scores and shared dates visible in the result. The joint plan uniquely calls
8 WT rows correctly and ties on 8 WT rows. The product plan calls 16 WT
rows correctly and has no ties. Neither plan correctly identifies a reserved
mutant row. This test concerns construct signatures in published data. It
leaves latent mechanisms and prospective choice open.
[Original information criterion](https://doi.org/10.1214/aoms/1177728069)

## Assembly calibration across exposures

For an exact two-state composition, the contrast is the change in the
fraction of state 2 times the activity difference between state 2 and
state 1. Use previously checked contrasts on the same context, with identical
state calibration and a shared, exactly bounded observed reference. A
negative fraction change reverses the interval endpoints. An unchanged
fraction allows only a contrast compatible with zero. Each matched observation
constrains the difference, and all can coexist only if their intersection
with the initial activity calibration is nonempty. Uncertain or missing
shared reference evidence remains unresolved.

In the constructed example, moving the dimer fraction from 0.5 to 0.75
with a change of +1 s⁻¹ requires a dimer-minus-monomer difference of 4 s⁻¹.
Moving it from 0.5 to 0.25 with a change of −0.5 ± 0.125 s⁻¹ requires
[1.5, 2.5] s⁻¹. Each observation can fit separately, while the two
intervals have no shared point. Replacing the second change with
−1 ± 0.125 s⁻¹ restores compatibility at 4 s⁻¹. The test concerns contrasts
and leaves absolute activity fits and varying per-state activity open.

## Provider gates

The LandscapeMT checkout is at `3807806f00b5` and the package is absent from
the shared environment. The refreshed remote advanced four commits to
`3a2d0341dc41`. An isolated source projection of that exact revision still
stops at the eager BenchLab `_rust` import before the basin estimator runs.
The inspected issue and release responses yielded the previous handoff and
no published release. TopoMT moved to `50e72606824e` with its DFND static molecular
panel. The changed paths and profiling issue supply no new PFK fpocket
execution. Resume the specific consuming tests when the owning work
provides the required import/profile evidence or a suitable allocation.
[LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7) ·
[TopoMT #206](https://git.uibcdf.org/MolI/topomt/issues/206)

[Execution receipt](validation/paired_evidence/README.md)
