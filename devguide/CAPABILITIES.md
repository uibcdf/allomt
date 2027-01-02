# Implemented capabilities

AlloMT evaluates allosteric sites, mechanisms and design choices from prepared
structures and supplied numerical or experimental evidence. Its results carry
the original molecular selections, observed contexts and the bounds or
diagnostics that support a decision. The
[case catalogue](COOKBOOK.md) points to executed evidence and runnable
examples. The [development checkpoint](CHECKPOINT.md) identifies the tested
source, the limits of the latest applications and open questions.

## Evidence, structural and mechanistic workflows

| Workflow | Public operations | Inputs and results |
| --- | --- | --- |
| [Assemble target evidence](predictive_planning.md#target-evidence) | `assemble_target_evidence` | Curated observations, exact molecular/assay contexts and source receipts. Retains unverified claims, unknown contexts, synthetic controls and compatible opposing directions; no inference from retrieval silence. |
| [Choose a discriminating measurement](predictive_planning.md#discriminating-the-next-measurement) | `plan_mechanism_measurement` | Declared allostery hypotheses, priors, categorical likelihoods and comparable costs. Returns expected information, conditional outcomes and one affordable choice, or no informative choice. |
| Compare candidate sites | `analyze_candidate_sites`, `assess_sites`, `prioritize_sites`, `compare_site_regions` | Prepared receptor, candidate selections, geometry scores, perturbation–response results and functional regions. Returns mapped responses, rankings, model sensitivity and contrasts against controls. |
| Build structural controls | `prioritize_matched_sites`, `prioritize_residue_matched_sites`, `extract_distal_footprints` | Supplied pockets, residue contacts and spatial or size criteria. Returns matched comparisons and distal, contact-connected footprints linked to their parent pockets. |
| Compare spectral evidence | `assess_spectral_site_evidence`, `prioritize_apop_size_adjusted`, `combine_site_ranks` | Provider ESSA or mechanical APOP observations. Returns mapped shifts, size-adjusted comparisons and rank combinations on shared candidates. |
| Compare matched receptor states | `compare_site_states`, `compare_site_motion`, `prioritize_state_selective_sites`, `prioritize_residue_matched_state_sites`, `prioritize_state_design_sites`, `explain_state_design_site` | Matched receptors, perturbation models and explicit functional receivers. Returns state contrasts, aligned motion comparisons, site shortlists and sensitivity to residues or route masks. |
| [Find and test communication paths](communication_routes.md) | `compare_communication_routes`, `compare_ensemble_routes`, `compare_ensemble_site_availability`, `select_ensemble_sites` | Mapped contacts, model correlations, fixed paths or route families, weighted frames and site accessibility. Returns ranked alternatives, rerouting after masking, redundancy, same-frame pocket and route support, and eligibility under explicit coverage constraints. |
| [Measure current through competing branches](communication_flow.md) | `assess_communication_flow` | A mapped contact model and one pair of reference representatives. Returns absolute current per eligible edge and intermediate, a conservation check, exclusions and disconnection. |
| Prepare or evaluate a mapped design handoff | `capture_site_features`, `capture_ensemble_site_features`, `generate_site_pharmacophores`, `evaluate_site_poses` | An assessed site or qualifying pocket frame and configured provider calls. Retains the selected atom identities, frame and chemical state through native hypothesis generation and checks supplied poses in receptor coordinates. |
| Validate sites and structural decisions | `evaluate_site_recovery`, `summarize_recovery_panel`, `evaluate_ensemble_site_panel`, `evaluate_ensemble_site_relay_panel` | Frozen sites or outcomes. Compare localization, rank coverage and paired decisions for accessibility, a relay edge and complete routes. Require a hit on [each subunit](interface_site_recovery.md) and optionally set [`min_subunit_recall`](subunit_recall.md). |

[Structural workflow and controls](archive/first_scientific_workflow.md) ·
[Same-frame pocket selection](ensemble_site_selection.md) ·
[Complete routes and relay](ensemble_site_relay_panel.md)

## Functional, thermodynamic and design workflows

| Workflow | Public operations | Inputs and results |
| --- | --- | --- |
| Interpret measured functional modulation | `assess_functional_modulation`, `assess_paired_functional_modulation`, `assess_functional_dose_profile`, `assess_paired_functional_dose_profile` | Matched probe and intervention conditions, units, normalization and measurements or independent replicate blocks. Returns modulation contrasts, intervention-only effects, dose profiles and coverage. |
| Compare probe effects between preparations | [`compare_response_scales`](response_scales.md) | Matched readout pairs, response kind, explicit tolerance and optional bounds. Returns context mismatches, additive and relative effects, predictions and interval decisions. |
| Select candidates and tested doses | `select_functional_candidates`, `select_functional_candidates_across_contexts`, `select_allosteric_doses` | Measured effects and explicit objectives at declared exposures. Returns selections, rejections and unresolved decisions across probes, assays or receptors. |
| Predict equilibrium linkage | `predict_ensemble_linkage` | Ligand-free state fractions and two sets of relative association factors. Returns conditional distributions and a reciprocal association ratio under within-state independence. |
| [Compare homotropic binding and populations](cooperativity_energetics.md#work-through-a-dimer-example) | `assess_dimer_cooperativity`, `predict_dimer_occupancy`, `assess_dimer_population_coupling` | Stepwise affinities, free or total ligand and three measured occupancy states. Returns multiplicity-corrected coupling, an independent-site alternative when feasible, normalized fractions and resolution limits. |
| [Check binding energetics and calorimetric closure](cooperativity_energetics.md#work-through-matched-calorimetric-contrasts) | `compare_binding_energetics` | Matched context, ligand, Kd, enthalpy and total entropy terms. Returns signed contrasts, directions under supplied bounds and residuals at each point. |
| [Interpret measured ligand binding kinetics](binding_kinetic_evidence.md) | `assess_binding_rates`, `compare_binding_rates`, `assess_kinetic_mutant_cycle`, `predict_binding_fraction` | Supplied elementary on/off rates, equilibrium provenance, matched perturbations and fixed free ligand. Returns affinity and residence estimates, signed log-ratio contrasts and partial or finite-time predictions. |
| [Bound equilibrium linkage over population mixtures](ensemble_linkage_sensitivity.md) | `assess_ensemble_linkage_sensitivity` | Two complete population vectors with one shared set of binding factors. Returns enclosing association-ratio bounds and the direction over every mixture of the vectors. |
| [Test three-site linkage](three_site_linkage.md) | `predict_pairwise_triple_weight`, `assess_three_site_linkage` | Seven site-resolved weights predict triple occupancy weight under a pairwise model. All eight give three conditional pair comparisons, a shared interaction factor and the coupling change in kJ/mol. |
| [Separate fluctuation changes](reporter_fluctuations.md) | `decompose_reporter_fluctuations` | Matched state fractions and conditional moments of a dimensionless reporter. Returns the reweighted reference and three signed contributions to its variance change. |
| [Compare two-state exchange](two_state_exchange.md) | `compare_two_state_exchange` | Opposite directed rates in two conditions. Returns changes in stationary population and relaxation time, with a finite-time comparison for a shared initial fraction. |
| [Measure reporter dependence](reporter_dependence.md) | `compare_reporter_dependence` | Synchronized labels for two reporters and a shared state, with optional required states. Returns marginal and conditional information, missing state coverage, a common-weight contrast when supported and optional exact block tests. |
| [Analyze dihedral coupling](cards.md) | `analyze_cards` | Continuous segments with periodic core definitions and synchronized angles. Returns CARDS rotamer and regime labels, time estimates, four pair correlations, their normalized sums and coverage. |
| [Assess CARDS sampling](cards_sampling.md) | `assess_cards_sampling` | Independent, aligned trajectories of equal length. Returns one prespecified pair score, an optional whole-trajectory permutation tail and a separate bootstrap spread with coverage counts. |
| [Compare sequence covariation](site_coevolution.md) | `assess_site_coevolution` | Mapped family alignment and two residue sets. Returns alignment coverage, row weights, entropy and raw and background-corrected information for each requested pair. |
| [Build a motion network](pdz2_motion.md#build-a-motion-network) | `build_motion_network` | Relative displacement covariances and contact counts from separately centered runs. Returns per-run correlations, contact fractions and a signed communication model with equal run weights. |
| [Compare condition shifts with sampling variation](pdz2_contrast.md) | `compare_pair_variation` | Two disjoint samples per condition on common atom pairs. Returns within and between differences, both split products and their mean for signed correlations, magnitudes or community coassignment. |
| [Compare communities of motion](violin_communities.md) | `compare_violin_communities` | Aligned contacts, correlations and optional backbone and side-chain pairs. Returns weighted and contact-only hierarchies, modularity, crossing contacts, split residues and pairwise changes in membership and connectivity. |
| [Assess community stability](violin_consensus.md) | `assess_violin_consensus`, `ViolinConsensus.replication` | A complete panel of mapped violin results. Returns pairwise agreement, coverage, unanimous cores and matched contrasts across settings, tie orders and replicates. Check which changes [repeat or reverse on withheld runs](pdz2_holdout.md) for weighted and contact graphs. |
| [Perturb local stiffness](violin_stiffness.md) | `scan_violin_stiffness` | Gaussian network factories, group indices and dimensionless factors. Returns changes in membership, modified contacts, outside pairs, signed correlation evidence and controls for topology and global scale. |
| [Follow fixed pairs across conformations](conformer_stiffness.md) | `scan_stiffness_reporters` | Matched Gaussian networks, target groups, atom pairs and spring factors. Returns all signed responses, including unchanged and noncontact pairs, with sample identifiers, checks on contacts and uniform scaling, and the unaffected atom set. |
| Interpret thermodynamic and conformational evidence | `assess_thermodynamic_coupling`, `compare_state_populations`, `compare_state_kinetics`, `assemble_conformational_design_evidence`, `attach_state_kinetics` | Supplied binding, population or transition-rate observations. Returns coupling estimates and reciprocal closure, changes in occupancy and kinetics, and compatible linked evidence for a design question. |
| Combine structural state and functional objectives | `select_conformational_candidates`, `select_allosteric_candidates` | Supplied population, kinetic and functional evidence with matched biological and exposure contexts. Returns decisions that retain incompatibility and missing observations. |
| Compare mutations and rescue | `compare_mutation_modulation`, `assess_mutation_epistasis`, `assess_mutation_rescue`, `assess_mutation_sensitivity`, `map_mutation_hypothesis` | Matched assay conditions for variants and reference, with mapped substitutions when available. Returns epistasis, rescue, intervention sensitivity and probe-capacity checks. |
| Compare assemblies and functional effects | `compare_assembly_distributions`, `compare_assembly_responses`, `assess_assembly_function`, `select_assembly_candidates` | Supplied oligomer fractions and their normalization basis, ordered interventions and compatible function. Returns redistribution and conditional effects, a declared mixture-model check and an exposure decision. |
| Plan measurements and validate decisions | `identify_measurement_gaps`, `plan_measurements`, `evaluate_design_decision_panel`, `evaluate_dose_selectivity_panel` | Unresolved criteria, allowed measurements and costs, or frozen reference cases. Returns prioritized experiments or paired coverage and agreement metrics. |

[Equilibrium forecast](ensemble_linkage.md) ·
[Equilibrium coupling](thermodynamic_coupling.md) ·
[Conformational selection](conformational_selection.md) ·
[Joint design objectives](allosteric_selection.md) ·
[Measurement planning](measurement_planning.md)

## Recent interpretation and validation operations

The [R17 cases](sequential_validation.md), [R18 cases](nmr_model_discrimination.md)
and [R19 cases](nmr_functional_validation.md)
extend the catalogue below. These operations consume declared observations or
models; the linked protocols distinguish analytical controls, molecular replays
and unresolved empirical/provider gates.

| Workflow | Public operations | Output and boundary |
| --- | --- | --- |
| [Choose a second measurement under dependence sensitivity](measurement_value.md#prioritize-a-second-observation) | `blend_joint_measurement_likelihoods`, `plan_two_step_mechanism_measurements`, `assess_paired_block_loss_gain` | Preserve calibrated marginals, require minimum conditional information, and compare finite paired losses by experimental block. |
| [Re-cut nuclear cluster matrices](measurement_value.md#pka-sensitivity-across-the-cutoff-grid) | `assess_chesca_nuclear_thresholds` | Track H/N co-clustering and combined-channel discrepancies across explicit cutoffs on the same residue axes. |
| [Fit bounded absolute assembly activity](measurement_value.md#fit-common-absolute-assembly-activities) | `fit_bounded_two_state_activities` | Common two-state activities from matched absolute observations and bounded normalized fractions, including incomplete and infeasible cases. |
| [Compare separately measured nuclear shifts](paired_evidence.md#independent-nuclear-channels-on-the-concordant-pka-axis) | `compare_chesca_nuclear_clusters` | Proton, nitrogen and combined-shift complete-linkage cuts, common cluster memberships and unresolved channels. |
| [Calibrate paired measurements and verify category coverage](paired_evidence.md#paired-calibration-and-laci-reserved-dates) | `calibrate_joint_measurements`, `summarize_categorical_outcome_coverage` | Complete labelled blocks, consistent marginals and pair tables, independent reference and conditional score coverage. |
| [Check simultaneous assembly contrast feasibility](paired_evidence.md#assembly-calibration-across-exposures) | `check_shared_two_state_calibration` | Exact two-state fractions and an exact shared observed reference constrain one activity difference across distinct exposures. |
| [Check residue-cluster sensitivity](evidence_calibration.md#pka-correspondence-and-cluster-sensitivity) | `cluster_chesca_complete_linkage`, `assess_chesca_cluster_sensitivity` | Complete-linkage cut of a received correlation matrix. Condition-deletion co-clustering and pair coverage on a fixed eligible axis. |
| [Calibrate and verify outcome forecasts](evidence_calibration.md#categorical-calibration-and-reserved-observations) | `calibrate_categorical_outcomes`, `assess_categorical_forecasts` | Declared blocks, symmetric pseudocounts, disjoint verification and a fixed baseline. Brier and logarithmic loss retain zero support. |
| [Challenge a redistribution-only assembly model](evidence_calibration.md#communication-and-assembly-controls) | `check_assembly_activity_contrast` | Match exposure history and physical normalization. Compare an observed point and enclosing interval to the shared-calibration range. |
| Interpret NMR perturbations | `analyze_chespa`, `analyze_chesca_correlations`, `decompose_chesca_shifts`, `compare_chesca_condition_groups`, `assess_chespa_replicates` | Signed projections, residue/condition correlations, reference-relative SVD and paired-experiment uncertainty. PKA raw panels received; conflicting assignments, absent activity labels and independent molecular replicates remain explicit. |
| Classify mutation-effect reversals | `classify_mutation_sign_epistasis` | Separate strict single/reciprocal sign changes from unresolved bounds and neutral effects on the received response scale. GRB2 has 602 abundance-controlled cycles; shared controls and incomplete uncertainty qualification remain. |
| Challenge paired route intermediates | `assess_paired_route_masks` | Baseline/single/double masks and strongest-path product interaction on a fixed graph. Analytical redundancy controls and DHFR cutoff sensitivity; no relaxed-mutant or causal interpretation. |
| Test substituent and occupancy linkage | `predict_substituent_population_linkage`, `predict_population_linkage`, `decompose_substituent_nonadditivity` | Separate three-population forecasts from observed four-ligand state diagnosis. HCN4 illustrates the restricted forecast's failure. |
| Preserve replicate uncertainty | `assess_functional_prediction_gain`, `assess_replicate_epistasis` | Resample independent paired test blocks or complete mutant cycles. No eligible same-date LacI four-construct cycle was found. |
| Refine allostery experiment choice | `update_mechanism_hypotheses`, `assess_mechanism_planning_robustness`, `plan_two_step_mechanism_measurements`, `update_two_step_mechanism_hypotheses`, `assess_mechanism_forecasts`, `decompose_mechanism_forecast_quality` | Observed conditional updates, finite-scenario regret, dependent two-step plans, probability scores and an exact reliability/resolution/uncertainty partition. Likelihoods are supplied, not fitted; sparse forecast groups are flagged. |
| Check trajectory and alignment support | `assess_cards_eligibility`, `assess_lineage_covariation` | Regime coverage and conditional sequence information. Missing support and lineage sensitivity remain distinct from absence of allostery. |
| Bound assembly activity and changes | `bound_assembly_activity`, `bound_assembly_activity_contrast` | Box/simplex activity ranges and differences with shared calibration, including attaining witnesses, missing data and work budgets. |

## Scientific credit

Use `attribution` to include completed calculations in the current Ackredit
session. The [credit guide](scientific_credit.md#which-references-appear)
lists the operations that retain offline references, data sources and
software versions.

## Scientific inputs and component boundaries

AlloMT owns the allosteric comparisons, objectives, interpretation and
evidence trail. TopoMT supplies pocket detection. ElastNetMT supplies elastic
network models and numerical responses. PharmacophoreMT supplies native
pharmacophore modeling and screening. BindingMT supplies docking and binding
predictions and energetics. Molecular representation and structure operations
come from MolSysMT. General landscape sampling and state estimation are
coordinated with LandscapeMT. The shipped examples use each provider at its
declared boundary. Actual compatibility and experimental scope are recorded
with each case. [Component responsibilities](COMPONENT_RESPONSIBILITIES.md)

The [29 December audit](CAPABILITY_AUDIT.md) maps each research objective
to the available evidence, remaining limitations and proposed checks.
