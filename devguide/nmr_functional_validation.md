# NMR interpretation and dependent evidence

**Owner:** [MolI/allomt#96](https://git.uibcdf.org/MolI/allomt/issues/96).
**Round:** R19, 2026-12-31. [Execution receipt](validation/nmr_functional_validation/README.md).
The researcher commissions ten further milestones. These are bounded extensions
of R18, with distinct analytical, molecular and still-unreceived evidence.

| Milestone | Delivered operation or case | Scientific boundary |
| --- | --- | --- |
| 1. CHESCA SVD | `decompose_chesca_shifts`; rank, scores, loadings and reconstruction | Degenerate axes are flagged; components are not automatically binding or activation. |
| 2. Condition/function comparison | `compare_chesca_condition_groups` | Independent labels and an explicit cutoff; partition agreement is descriptive. |
| 3. Published molecular NMR | Three deposited PKA panels, four conditions each | Receiving completed; cross-construct interpretation withheld for documented assignment discrepancies. |
| 4. Paired CHESPA uncertainty | `assess_chespa_replicates` | Whole independent experiments; no invented replicates or intervals on unresolved reference axes. |
| 5. HCN4 calibration sensitivity | 768 shared-calibration scenarios | Finite sampled extrema, not confidence intervals or global nonlinear bounds. |
| 6. Sign epistasis | `classify_mutation_sign_epistasis`; 602 controlled GRB2 cycles | Point, enclosing-bound and neutral-margin conclusions remain separate. |
| 7. Observed dependent experiments | `update_two_step_mechanism_hypotheses` | Follows the selected conditional branch; no independent reuse of marginal likelihoods. |
| 8. Forecast quality partition | `decompose_mechanism_forecast_quality` | Exact identical-probability groups; sparse groups cannot establish calibration. |
| 9. Paired communication masks | `assess_paired_route_masks`; analytical and DHFR cases | Fixed graph deletion, without structural relaxation or functional/causal claims. |
| 10. Receiving and catalogue | Tests, executable cases, credits, inputs, retained receipts and design records | Provider and empirical gates remain owner-linked; no full-suite or release qualification claim. |

## NMR contracts and PKA case

CHESCA follows [Selvaratnam et al. (2011)](https://doi.org/10.1073/pnas.1017311108).
For each complete residue, combine signed shifts as H + 0.2 N by default.
SVD uses condition-minus-reference columns centered across residues. NumPy supplies
the numerical decomposition. Report every thin-SVD component, relative numerical
rank, variance fractions and reconstruction residual. A fixed sign convention
does not remove rotational ambiguity in degenerate subspaces. Missing assignments,
unresolved variation and zero centered variance remain explicit.

The condition stage correlates conditions across a caller-declared eligible
residue set and applies absolute-correlation single linkage at a supplied cutoff.
It compares partitions to separately supplied binding/activity labels. Unknown
labels or undefined condition variance withhold interpretation. A whole-protein
comparison is not a substitute for an independently justified cluster selection;
single linkage can chain less-correlated pairs. No CHESCA-CL implementation or
threshold fitting is claimed.

The [frozen PKA protocol](pka_nmr_receiving.md) precedes numerical table analysis.
The [deposit](https://doi.org/10.13020/7DB9-VD97), licensed CC BY 3.0 US, contains
apo, ADP, ATPgammaN and ATPgammaN/PKI tables. The two JC folders are alternate
representations, not independent constructs or replicates. The corresponding
[paper](https://doi.org/10.1038/s42003-021-01819-6) and its
[author-name correction](https://doi.org/10.1038/s42003-021-02006-3) were checked.
The bibliography uses the corrected name Sanford M. Simon.

| Deposited panel | Complete eligible profiles | Linked pairs at 0.98 | Linked pairs retaining threshold after every condition deletion | First-component variance fraction |
| --- | ---: | ---: | ---: | ---: |
| C_1-350 | 149 | 360 | 145 | 0.781662 |
| JC_18-404 | 130 | 339 | 97 | 0.773451 |
| JC_1-404 | 186 | 568 | 181 | 0.914931 |

These are separate descriptive panels, with unequal assignment coverage. They do
not establish a cross-construct gain/loss of coupling. In the short JC panel,
position 48 has conflicting I/T assignments and is excluded throughout. The full
JC tables contain unrecognized `G308N-NH` and `E38N-7HN` labels. The apparent +55
number relation has 2, 2, 5 and 5 missing or unequal entries across the four
conditions. All raw values and discrepancies are retained without repair.
WT Ser262 versus JC Glu311 alignment anchors add systematic uncertainty.
All-residue condition clusters fail to reproduce the four distinct ligand labels;
activity compatibility remains unknown because matched activity labels are absent.
Neither PKI binding nor an SVD direction is called activation.

`assess_chespa_replicates` reuses the existing CHESPA projection on mean paired
shifts. It resamples whole blocks, including both nuclei, all conditions and all
residues. The ratio of means differs from the mean of ratios. Any unresolved
bootstrap reference withholds that residue's interval; a single experiment has
none. The analytical common-offset case retains X=0.5; another exposes the
ratio-of-means distinction and an unstable denominator. Small replicate counts
and shared calibration bias limit coverage even when an interval is computable.
No experimental replicate uncertainty is inferred for the deposited PKA panel.

## HCN4 and GRB2 cases

[HCN4 sensitivity example](../examples/compare_hcn4_calibration_sensitivity.py)
reuses the pinned Table S1 and Eq. S3 input from Boulton et al. Eight reported
central-plus/minus-error inputs define 256 corners, each tested at assumed apo
populations 0.90, 0.95 and 0.99. Each input has one shared value per scenario.
Transition-only gamma spans 7.602666–11.074865; observed gamma spans
16.513877–23.133903. The transition-only/observed fraction spans
0.343555–0.640412 and never exceeds one in the tested grid. Diagnosed state
nonadditivities span 1.054690–1.876106 and 18.365689–30.342053.
Negative projected activation values remain signed, not clipped. The grid
does not assign scenario probabilities, reconstruct covariance or bound untested
interior points. The fourth ligand enters diagnosis separately from the forecast.

[GRB2 sign example](../examples/compare_grb2_sign_epistasis.py) reuses the
602 complete binding cycles passing R18's fixed abundance-control rule. The
definition follows [Weinreich, Watson and Chao (2005)](https://doi.org/10.1111/j.0014-3820.2005.tb01768.x):
assess each mutation on WT and the other mutation's background. One reversal is
single sign epistasis; two are reciprocal. Neutral or uncertain effects withhold
strict decisions. Use the exact received response field, not another modulation.

At zero neutral margin, points classify 225 single-sign, 48 reciprocal-sign and
329 no-reversal cycles. Enclosing bounds leave 555 unresolved, establish
40 no-reversal and 3 single-sign cases, and establish a reversal with unresolved
reciprocity in 4 others. No bounded reciprocal classification remains. At margin
0.1, 600 are unresolved and 2 have no reversal. Shared controls preclude treating
602 cycles as independent tests, and enclosing bounds are not simultaneous
confidence intervals. Binding reporter fitness is not automatically organismal
fitness, and abundance preservation alone does not establish allostery.

## Dependent observations and forecast quality

[Analytical example](../examples/compare_dependent_evidence.py) begins with two
individually uninformative reporters. Their supplied joint model distinguishes
concerted from decoupled behavior. After A=low, the posterior remains (0.5, 0.5)
and the selected next experiment is B. Observing B=high produces (0, 1) with
joint outcome probability 0.25. The operation reuses the plan's conditional
posterior; it does not re-execute information-gain planning or earn its citation
again. Wrong questions/measurements are rejected; modeled zero-support outcomes
retain zero probability and no posterior.

[Murphy's vector partition (1973)](https://doi.org/10.1175/1520-0450(1973)012%3C0595:ANVPOT%3E2.0.CO;2)
gives Brier = reliability - resolution + uncertainty under the existing
multiclass sum convention. Group exact probability vectors, without rounded bins.
The eight-block analytical control has components 0, 0.125 and 0.5, yielding
0.375 versus the constant baseline's 0.5. Configurable minimum group size marks
sparse groups; the partition alone provides no population-calibration guarantee.
Empirically calibrated allostery likelihoods and independent prospective outcomes
remain missing.

## Paired communication masks

The operation reuses contact-filtered -log(abs(correlation)) path costs and public
NetworkX shortest-path operations. Evaluate no mask, either intermediate alone,
and both together. Relative strongest-path product is q; report
q_AB - q_A - q_B + 1. Baseline disconnection and numeric underflow remain distinct
from exact deletion-induced disconnection. Endpoints cannot be masked.

Parallel equal branches give (q0,qA,qB,qAB)=(1,1,1,0), interaction -1;
serial intermediates give (1,0,0,0), interaction +1. This is a graph contrast,
not genetic epistasis, WISP alternative-path enumeration or a relaxed mutant model.

[DHFR case](../examples/compare_dhfr_route_pairs.py) uses the pinned 1RX2 template,
159 C-alpha nodes, MolSysMT contacts and ElastNetMT all-mode GNM correlations.
The previously nominated pairs (7,14) and (24,25), sources 121/120 and target 27
are examined at contact cutoffs 8/7/9 angstrom. All 12 configurations remain
connected. At 7 angstrom, masking (24,25) yields relative strengths 0.006009 and
0.008519 for the two sources, while 9 angstrom gives 1 for both. The strong
cutoff sensitivity argues against treating this as a stable functional prediction.
No measured double-mutant validation or simulation was added.

## Remaining gates

Resolve PKA assignment/representation discrepancies before cross-construct
comparisons; obtain independently replicated shifts and matched functional labels.
Retain independent mutation-cycle blocks, empirically supported forecast models,
matched assembly activity and causal route challenges as distinct data needs.
TopoMT #206 owns PFK profiling; LandscapeMT #7 and AlloMT #88 own executable
landscape receiving. Unchanged provider failures were not repeated. Broader
method development stays open; these cases do not define a universal allostery
model or the limits of N01–N13/P01–P10.
