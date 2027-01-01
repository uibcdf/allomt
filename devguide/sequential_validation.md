# Sequential inference and validation

Owner: [MolI/allomt#94](https://git.uibcdf.org/MolI/allomt/issues/94), commissioned
after [R16](predictive_planning.md). This R17 increment advances the ten follow-ups
without changing the accepted N01–N13/P01–P10 scope or requiring one universal
allostery model. Public operations, executed controls and molecular validation
are distinct claims. The [execution receipt](validation/sequential_validation/README.md)
records the exact source inputs, environment, tests and retained artifacts.

**R19 credit correction:** the observed GRB2 cycle example now uses a data-only
source citation branch. Its earlier reuse of rank-evaluation credit incorrectly
added Spearman/SciPy. Numerical cycle outcomes are unaffected. The correction and
real-session exclusion guard are recorded in [R19](nmr_functional_validation.md).

| Milestone | Delivered evidence | Remaining limit |
| --- | --- | --- |
| 1. Observed mechanism updates | `update_mechanism_hypotheses`; observed, failed-acquisition and unsupported outcomes | Likelihood calibration remains the caller's scientific responsibility. |
| 2. Robust experiment choice | `assess_mechanism_planning_robustness`; stable and changing scenario winners | Finite declared scenarios do not cover every plausible model. |
| 3. Paired prediction gain | `assess_functional_prediction_gain`; LacI date-block replay | Fixed training predictions; the example retains separate two-axis uncertainty. |
| 4. Direct-response epistasis | Extended `assess_mutation_epistasis`; observed GRB2 double-mutant cycles | Fitness nonadditivity is not by itself causal allostery. |
| 5. Lineage sensitivity | `assess_lineage_covariation`; grouped controls and published SH3 seed | Coarse group conditioning is not a phylogenetic model. |
| 6. CARDS eligibility | `assess_cards_eligibility`; burst controls and saved pentalanine at two cadences | No eligible molecular disorder contrast received. |
| 7. Population linkage | `predict_population_linkage` and distinct `predict_substituent_population_linkage`; HCN4 reproduction | HCN4 uses an assumed apo calibration and is retrospective; independent two-ligand validation remains open. |
| 8. Assembly activity bounds | `bound_assembly_activity`; feasible witnesses and unknown-activity control | A matched molecular activity/fraction calibration is still missing. |
| 9. PFK mechanics | Public dense-solver route and one measured bounded attempt | Timed out; no paired mechanical ranking available. |
| 10. LandscapeMT receiving | Reproduced import failure and [concrete provider proposal](validation/sequential_validation/landscape-provider-proposal.md) | Actual provider execution awaits resolution of LandscapeMT #7. |

## Hypotheses after an observation

`MechanismObservation` identifies the exact molecular question, experiment,
outcome and observation provenance. Updating a previously declared plan reuses
its conditional posterior. A zero-probability outcome returns
`outside_model_support`, with no updated hypotheses. Unknown labels or changed
construct/conditions are rejected. Unrepresentable positive predictive/posterior
probabilities raise an error instead of silently eliminating model support.

The synthetic exchange/population control starts at equal prior probabilities.
An observed slow result gives (0.9, 0.1), fast gives (0.1, 0.9), and acquisition
failure leaves (0.5, 0.5). The result is conditional on the observation model,
not proof that either mechanism exhausts reality. A subsequent plan needs
likelihoods conditional on the evidence already used; repeat independence is
never automatically assumed.

`MechanismPlanningScenario` supplies matched plans differing only in priors or
likelihoods. The robustness operation reports each information range, scenario
winners and worst regret. It applies [Savage's minimax-regret criterion](https://doi.org/10.1080/01621459.1951.10500768)
to the information utilities already calculated by the planner. Regret is the
best affordable information minus candidate information in each scenario.
Unaffordable candidates have no decision regret; exact feasible ties use cost
then identity. No informative affordable experiment means no selection.

The three priors 0.2/0.5/0.8 retain the time-resolved experiment, with
0.2862–0.4248 bits. A separate counterexample has different scenario winners,
while the minimax-regret choice is a third, moderately informative experiment.
These ranges are scenario summaries, not confidence intervals.

## Prediction gain on independent test blocks

`FunctionalPredictionBlock` keeps an observation, baseline prediction and proposed
prediction together. The operation compares absolute errors on the same declared
endpoint/unit and gives every independent block equal weight. It enumerates all
ordered bootstrap draws when the budget permits; otherwise it uses a seeded
Monte Carlo bootstrap. [Efron (1979)](https://doi.org/10.1214/aos/1176344552) is
credited only when resampling actually executes. A single block has no interval
or resolved useful-gain claim. Bounds attached to individual observations are
retained but are not implicitly sampled.

The LacI replay preserves the original pre-February WT fit and reserved paired
experiment dates. Gain means are 0.24955, 0.46800 and 0.11411 for Q21A, Q21M and
Y20I. Conditional test-block percentile intervals are [0.07657, 0.35784],
[0.40781, 0.54250] and [0.01321, 0.21502]. Only Q21M exceeds the study's 0.25
gain threshold throughout its interval. The prior example's separate source-and-
target resampling remains present: a fixed-training interval is not a replacement
for training uncertainty. Variants share calibration and some dates and are not
independent families, laboratories or biological discoveries.

## Observed mutation cycles and sequence groups

The optional epistasis `response` selects `modulation` (the compatible default),
`intervention_at_fixed_probe`, `probe_only` or `combined`. Epistasis remains
double minus first minus second plus reference on that chosen assay scale.
`additive_response` exposes the expectation; `additive_modulation` retains its
historical field name. The embedded mutation comparison records still describe
modulation. Missing assay arms remain missing. Incomplete cycles do not earn
epistasis-method credit. [Poelwijk et al. (2016)](https://doi.org/10.1371/journal.pcbi.1004771)
supplies the reference-dependent pairwise nonadditivity criterion.

The [frozen GRB2 protocol](https://git.uibcdf.org/MolI/allomt/issues/94#issuecomment-23530)
uses measured fitness from [Faure et al.](https://doi.org/10.1038/s41586-022-04586-4),
not fitted energies. Single-mutant outcomes were previously seen; double-mutant
responses were first opened after this protocol. Sequence identities and assay
membership are checked. Identical duplicated WT observations are one calibration,
not extra replicates. Every exact observed cycle is retained.

There are 32,258 complete binding cycles (528 doubles lack a single) and 62,189
abundance cycles (143 lack a single). Their median epistasis is 0.01667 and
0.00368 fitness units. Requiring both singles and the double to preserve
abundance leaves 602 binding cycles: 523 unresolved, 73 within the 0.1 margin,
four increased and two decreased. Componentwise value ±1.96 SE bounds are
propagated through the cycle; they are not simultaneous confidence intervals,
multiple-testing correction or proof of independent samples. Many cycles share
the same WT and single mutants. No energy model is fitted or credited.

`assess_lineage_covariation` compares pooled MI with MI conditional on caller-
declared sequence groups. Both tables use identical global weights from complete
columns; reweighting follows the existing >80% identity criterion. Gapped,
unmapped and undersized groups remain explicit. No APC correction executes in
this branch. Conditional MI follows [Cover and Thomas](https://doi.org/10.1002/047174882X.ch2);
optional weights credit [Morcos et al.](https://doi.org/10.1073/pnas.1111471108).

The published seed has 37 animal, 17 fungal and two amoebozoan rows including
the human reference. Their effective masses are 36, 17 and two. Of 1,035 mapped
pairs, 820 have complete columns: conditioning reduces MI for 94, leaves 40
unchanged and increases 686. Coarse ancestry conditioning can increase small-
sample association; these values cannot be relabeled as phylogenetically corrected
allosteric routes. Synthetic controls separately isolate association caused only
by group membership and association retained within both groups.

## CARDS support and recording cadence

`assess_cards_eligibility` consumes existing CARDS results and checks target,
recording interval, likelihood cutoff, dihedral atom identity and core definitions.
It counts ordered/disordered frames only where both reporters are assigned,
retains counts by segment, and requires a caller-declared pooled support threshold.
Counts are recording frames, not independent samples. The operation reuses labels
and does not re-credit CARDS as a newly executed analysis.

The synchronous/offset burst controls pass 25 frames per regime. The saved
5,000-frame pentalanine trajectory at 10 ps, and its 2,500-frame 20 ps subsample,
fail that criterion for every pair. The PDZ2 example now uses the same public
eligibility operation; its previous molecular results are not claimed to have
been rerun from the large archives. Eligible CAP/PDZ2 disorder traces remain a
data dependency. Equal cadence alone does not establish adequate resolution.

## Population forecasts and an observed model limitation

For two distinct noncompeting ligands, `predict_population_linkage` consumes
unbound and singly occupied state probabilities. Under within-state independent
binding it computes sum(q_modulator * q_probe / p_unbound), without arbitrary
affinity scales. The existing ensemble reference is retained. Every reference
state needs positive support; zero occupied support is an explicit boundary,
not a repair for unvisited states. Disjoint occupied support gives ratio zero
and no double-occupancy distribution. General state inference stays with
LandscapeMT.

The separate substituent operation implements [Boulton et al., Eq. 3](https://doi.org/10.1016/j.bpj.2020.07.038):
three ensembles are saturated with scaffold, first- and second-substituted ligands
at the same site. Within-state binding additivity predicts their nonadditivity
and fourth population. It must not be interpreted as simultaneous two-ligand
binding.

The [HCN4 input receipt](validation/sequential_validation/hcn4-inputs.json) uses
Table S1 and Eq. S3 from the original supplement. With the authors' assumed
apo inhibitory population 0.99, the transition-only prediction is 9.59896;
affinities give 19.58482. Predicted double-ligand Kd is 114.257 µM versus measured
56 µM; fractional activation is 0.01909 versus 0.33. Thus this restricted model
does not reproduce the fourth response. Apo assumptions 0.90/0.95/0.99 give
ratios 8.80568/9.24610/9.59896. No assumption is fitted to the fourth outcome.

This is a retrospective reproduction with rounded published inputs, shared
calibration and no covariance model. The published result was already known.
The source notes distinct NMR/fluorescence concentrations and incomplete
temperature metadata for fluorescence; actual cross-assay thermodynamic
qualification is not established here. A regression test changes both fourth
observations and published summaries and confirms the forecast is unchanged.

## Bounded assembly activity

`AssemblyActivityBounds` supplies fraction intervals and optional activity
intervals for an exhaustive assembly set. `bound_assembly_activity` preserves
physical context, exposure order, particle/subunit basis and normalization.
It finds sharp bounds for sum(fraction * activity) under a normalized bounded
simplex and independent interval constraints. Nonnegative fractions select
activity endpoints; fraction capacity is filled in activity order. Witness
fractions attain both bounds. This elementary optimization adds no borrowed
scientific model or false literature claim.

The monomer/dimer control yields [2.2, 5.2] per second, attained at (0.6, 0.4)
and (0.2, 0.8). Unknown dimer activity yields `missing_activity`, unless the
simplex forces its possible mass to zero. Infeasible bounds are rejected. These
are enclosing model ranges, not statistical intervals. PKM2, QR2 and PMM2 still
need matched independent activity calibrations; no biological interval was
invented to turn their previous source limitations into a result.

## Bounded computing and provider receiving

The [PFK protocol](validation/sequential_validation/pfk-dense-protocol.json)
adds explicit dense solving through ElastNetMT's public `solve_modes` operation.
It preserves the reference mapping, 10 Å cutoff, ten positive modes and no
communication calculation. The single-thread 4 GiB/60-second process timed out
after 60.10 seconds with peak RSS 744,856 KiB and no result. Without stage timings,
this is a pipeline timeout, not evidence identifying a defective numerical kernel.
Provider worktrees changed concurrently: the closeout revision inventory is not
an exact launch-time source snapshot. The attempt is operational evidence, not a
qualified benchmark of those later provider revisions.
No repeated longer run or mechanical ranking is claimed. A future measured run
needs an allocated longer budget and stage timing, with provider ownership intact.

LandscapeMT source `3807806f` still fails the unchanged public import before the
population estimator executes. The [provider-owned proposal](https://git.uibcdf.org/MolI/landscapemt/issues/7#issuecomment-23540)
defers BenchLab loading and specifies acceptance in fresh processes with and
without the native extension. No provider tree was patched, and no native build
was attempted. #88 and LandscapeMT #7 remain the actual receiving dependencies.
