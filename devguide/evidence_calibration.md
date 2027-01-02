# Cluster sensitivity, empirical forecasts and model challenges

R20 follows [R19](nmr_functional_validation.md) and advances N04/N05/N07/N08/N13
and P03/P06/P07/P08. The researcher commissioned ten further milestones. The cases
and evaluation rules are study choices. [Owning issue](https://git.uibcdf.org/MolI/allomt/issues/97)

| Milestone | Delivered evidence |
| --- | --- |
| 1. PKA assignment correspondence | 117 residues pass the provisional three-table-panel mapping rule. Conflicts and missing assignments remain in the audit. |
| 2. CHESCA complete linkage | `cluster_chesca_complete_linkage` cuts the received absolute correlation matrix by the weakest cross-pair. |
| 3. Condition-deletion sensitivity | `assess_chesca_cluster_sensitivity` reruns the clustering on the original eligible residue axis and reports pair coverage. |
| 4. Categorical calibration blocks | `calibrate_categorical_outcomes` receives one measured outcome per block and a declared symmetric pseudocount. |
| 5. Forecast verification | `assess_categorical_forecasts` scores held-out blocks with Brier and logarithmic loss and records zero support. |
| 6. Reserved LacI dates | Three variants evaluated individually against fixed baselines, with an additional empirical-frequency diagnostic. |
| 7. DHFR route control | 12 paired-mask cases compare GNM path weights with unit cost on identical eligible contacts. |
| 8. Assembly redistribution | `check_assembly_activity_contrast` compares a shared-calibration range with matched observed function. |
| 9. Provider receiving | Current source, issue and environment observations identify the remaining LandscapeMT and PFK gates. |
| 10. Reproduction and credit | Executable cases, independent tests, retained evidence, verified references and current catalogues. |

## PKA correspondence and cluster sensitivity

The frozen rule uses the [published PKA shift deposit](https://doi.org/10.13020/7DB9-VD97)
and the paper's description of a 69-residue domain replacing 14 WT residues.
The test compares WT and short JC author numbers greater than 14 and checks full
JC at +55. It requires matching residue identities, complete four-condition panels
and exact numerical agreement of the duplicated short/full JC amide shifts.
Any conflicting identity excludes that position. The same rule applies to every
position. The audit is retrospective and uses the existing CC BY 3.0 US files
without altering them. These conditions establish a provisional concordant
subset of the deposited tables. Calibration anchors and excluded positions
still limit broader construct interpretation.
[Paper](https://doi.org/10.1038/s42003-021-01819-6) ·
[Frozen rule](https://git.uibcdf.org/MolI/allomt/issues/97#issuecomment-23941)

The rule admits 117 of 319 audited positions. It excludes 13 replaced-region
positions, 17 missing identities, 170 incomplete panels, one conflicting
identity and one inconsistent complete JC profile. Both constructs exclude
Glu311 for unresolved shift variation, leaving the same 116-residue analysis axis.
The original R19 receipt still describes the aggregate mapping discrepancies.

Complete linkage merges the available cluster pair with the largest minimum
absolute cross-pair correlation, down to the supplied cut. Order residue IDs
to resolve ties reproducibly. The stage prevents weakly correlated pairs from
entering the same cluster through a chain of correlations. This implementation
covers the complete-linkage stage of Boulton and colleagues. Their subsequent
functional merging relies on experimentally described state labels and SVD.
[Original method](https://doi.org/10.1038/srep07306)

| Construct | Largest single-linkage cluster | Largest complete-linkage cluster | Pairs in complete-linkage clusters | Pairs recovered after all four condition deletions |
| --- | ---: | ---: | ---: | ---: |
| PKA-C | 65 | 4 | 84 | 13 |
| PKA-JC | 77 | 6 | 96 | 9 |

Delete each condition in turn at the original 0.98 cutoff. Track how often an
original co-clustered pair can still be evaluated and stays together. Constant
shortened profiles reduce coverage, and residues excluded in the full panel
stay outside it. Deletion changes the perturbation axis and measures
sensitivity to the supplied conditions. The four deletions share data.
Activity labels and independent shift replicates remain unavailable.

## Categorical calibration and reserved observations

The calibration uses counts of declared independent categorical observations.
With a positive symmetric pseudocount a, the predictive probability for
category i is (n_i + a)/(n + k*a). A zero pseudocount yields empirical
frequencies. The caller supplies the exchangeability assumption and maintains
stable original block IDs. The scorer rejects duplicate blocks and overlap
between calibration and evaluation. It retains equal-block multiclass Brier
loss and the negative logarithm in bits of the realized category probability.
At zero probability, a flagged block and JSON null represent infinite log loss.
Two infinite mean losses leave the relative log score unresolved.
[Johnson](https://doi.org/10.1093/mind/XLI.164.409) ·
[Good](https://doi.org/10.1111/j.2517-6161.1952.tb00104.x)

LacI reuses the published O2 operator, 260 repressors and 0/1000 µM IPTG
date pairs. Four WT dates before 2018-02-01 calibrate the three categories
decreased, within ±0.02 and increased. With a=1, counts (0,0,4) give
probabilities (1/7,1/7,5/7). The 6 Q21A, 8 Q21M and 4 Y20I reserved
variant-date observations all increased. The smoothed forecast scores
0.122449 Brier and 0.485427 bits for each variant, versus 0.666667 and
1.584963 for the uniform baseline. The point no-change baseline has infinite
log loss. An additional diagnostic selected after seeing the single-category
outcomes uses only the original WT counts. This empirical vector puts unit
mass on increase and scores zero on this panel. The comparison evaluates
retrospective transfer of an observed transcriptional category. It leaves
behavior for the other categories and mechanism-specific likelihoods open.
Variants can share dates and the same WT fit, so report them separately.
[Original experiment](https://doi.org/10.1073/pnas.1907869116) ·
[Data](https://doi.org/10.5281/zenodo.2721798)

## Communication and assembly controls

Compare the R19 DHFR masks with a uniform contact graph built from the same
eligible edges. Assign -log(|r|)=1 to each edge, making the control path cost
the hop count. At 7 Å, pair (24,25) produces large negative interactions for
both sources under both models. The weighted post-mask ratios are about
0.0060 and 0.0085, while the control gives 0.0498 in each case. At 9 Å
both models give 1 for this pair. With 8 Å, source 120 and pair (24,25),
the weighted interaction is about -0.0313 and the control interaction is zero.
This identifies where the contact arrangement already accounts for the
qualitative mask response and where weights change the result. All twelve
configurations stay connected. The readout is a fixed-graph path contrast.
The earlier functional data measure individual substitutions.
[DHFR structure](https://doi.org/10.2210/pdb1rx2/pdb) ·
[Functional case](dhfr_communication.md)

The assembly check compares independent activity observations to the R18
sharp contrast interval using matching molecular target, ordered exposures,
assay, units and normalization basis. It distinguishes point agreement from
intersections of enclosing intervals and reports the gap in activity units.
With a change range [-1.75,-0.5] s⁻¹, an observation [-0.1,0.1] is
separated by 0.4 s⁻¹. The point zero also lies outside the model when its
enclosure extends to -0.6, but that enclosure overlaps the model. Compatibility
indicates a feasible overlap under the declared shared calibration. A different
normalization withholds the comparison. The existing PKM2 replay remains a
separate molecular example with mismatched assembly and activity conditions.
[Original PKM2 case](assembly_function.md)

## Provider gates and evidence

LandscapeMT remains at `3807806f00b5` and is absent from the shared environment.
The tracker exposes no release in the inspected response. Its previous public
receiving attempt remains blocked at the eager native import. Resume the live
basin test when the provider publishes the import fix or a compatible artifact.
TopoMT advanced to `62857e4d4a4d` with DFND synthetic work. The changed library
files concern DFND, and the PFK profiling issue contains the existing R18 handoff.
A new fpocket profile or a suitable compute allocation is still needed.
[LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7) ·
[TopoMT #206](https://git.uibcdf.org/MolI/topomt/issues/206)

Provider working changes and repository divergence are retained in the receiving
snapshot. The DHFR run preserved identical ElastNetMT Python file hashes before
and after execution. See the [execution receipt](validation/evidence_calibration/README.md)
for commands, identities, checks, artifact hashes and cleanup.
