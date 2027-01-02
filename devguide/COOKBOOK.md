# AlloMT sample cases

Use the cases below to start from an executed workflow, inspect its inputs and
decide whether it addresses your allosteric question. The [capability guide](CAPABILITIES.md)
maps the workflows to the Python API. Start with the
[offline restart check](CHECKPOINT.md#offline-restart-check) to verify the
response panel before running examples that need shared structures.

The [binding kinetics tutorial](binding_kinetic_evidence.md) separates
on-rate and off-rate coupling in PDZ3, checks the alternative apparent
phase assignments for PSG, and reproduces a dissociation-only proxy
failure in M2. The portable control selects a time-resolved readout
for two equal-affinity hypotheses.

Start with [three first-use workflows](getting_started_cases.md) for
paired function, route controls and experiment choice. The
[cooperativity and energetics tutorial](cooperativity_energetics.md)
then covers a mass-balanced CAP model, three PDZ3 calorimetric
comparisons and the limits of transferring their thermodynamic signatures.

The [CAP–cAMP tutorial](cap_camp_cooperativity.md) reproduces sequential
binding thermodynamics, compares with equivalent independent sites, and
shows what reported fast and slow NMR dynamics add to the interpretation.
[Offline replay](../examples/replay_cap_camp_cooperativity.py)

The [PDZ3–CRIPT tutorial](pdz3_cript_coupling.md) compares frozen
structure-only rankings with published double-mutant cycles. It shows how
to check the residue map and four binding measurements, exclude direct
contacts, and compare weighted routes with distance and contact controls.
[Runnable example](../examples/compare_pdz3_cript_coupling.py)

[R22 cases](measurement_value.md) check the value of a second LacI measurement,
the sensitivity of PKA nuclear co-clustering and a common assembly activity
calibration. Commands, original data identities and preserved outputs appear
in the [execution receipt](validation/measurement_value/README.md).

- [Compare held-out second-readout value](../examples/compare_laci_measurement_value.py)
- [Re-cut the PKA nuclear matrices](../examples/compare_pka_nuclear_thresholds.py)
- [Fit bounded absolute assembly activities](../examples/check_absolute_assembly_activity.py)

[R21 cases](paired_evidence.md) compare independent NMR channels, calibrate
paired dose likelihoods and test simultaneous assembly constraints. The
[execution receipt](validation/paired_evidence/README.md) lists the fixed
protocols, coverage, commands and retained evidence.

- [Compare PKA proton and nitrogen cluster memberships](../examples/compare_pka_nuclear_clusters.py)
- [Replay paired LacI measurements and held-out choice](../examples/compare_laci_paired_measurements.py)
- [Compare joint and individual assembly compatibility](../examples/check_shared_assembly_calibration.py)

[R20 cases](evidence_calibration.md) compare concordant PKA assignments across
clustering criteria, verify forecasts on reserved LacI dates and challenge DHFR
route and assembly models using explicit controls. Their
[execution receipt](validation/evidence_calibration/README.md) gives commands,
sources, coverage and retained evidence.

- [Audit PKA assignment concordance and cluster sensitivity](../examples/compare_pka_cluster_stability.py)
- [Score categorical LacI forecasts against reserved dates](../examples/compare_laci_categorical_forecasts.py)
- [Check unit contact cost in paired DHFR masks](../examples/compare_dhfr_route_pairs.py)
- [Replay the assembly model compatibility controls](../examples/check_assembly_redistribution.py)

The [R19 NMR and dependent-evidence cases](nmr_functional_validation.md) complete
CHESCA decomposition/condition comparison and add paired NMR uncertainty,
mutation-effect sign classification, observed conditional experiments, forecast
partition and paired route masks. Read the [frozen PKA protocol](pka_nmr_receiving.md)
and [receipt](validation/nmr_functional_validation/README.md): published PKA panels
contain unresolved assignment discrepancies, and the molecular examples retain
their uncertainty and calibration limits.

- [Receive the published PKA chemical shifts](../examples/compare_pka_nmr_panel.py)
- [Test HCN4 shared calibration scenarios](../examples/compare_hcn4_calibration_sensitivity.py)
- [Classify observed GRB2 sign epistasis](../examples/compare_grb2_sign_epistasis.py)
- [Follow dependent observations and partition forecast error](../examples/compare_dependent_evidence.py)
- [Mask two DHFR route intermediates](../examples/compare_dhfr_route_pairs.py)

The [NMR and model-discrimination cases](nmr_model_discrimination.md) add CHESPA,
the CHESCA residue-correlation stage, HCN4 state-specific diagnosis, paired
mutant-cycle uncertainty, dependent experiment choice, probability forecast
quality and shared-calibration assembly bounds. Each case states its inputs,
expected result, executed credit and remaining biological qualification.
The preceding [sequential-validation cases](sequential_validation.md) retain
observed GRB2 cycles, paired LacI prediction benefit, lineage sensitivity,
CARDS support, hypothesis updates and population linkage.

- [Run the analytical NMR and decision controls](../examples/compare_nmr_model_controls.py)
- [Forecast and diagnose the HCN4 cycle](../examples/compare_hcn4_population_cycle.py)
- [Check eligible paired LacI mutant cycles](../examples/check_laci_cycle_blocks.py)
- [Replay observed GRB2 epistasis](../examples/compare_grb2_epistasis.py)
- [Run the sequential support controls](../examples/compare_sequential_controls.py)
- [Inspect PFK stage timing and provider gates](validation/nmr_model_discrimination/README.md)

The [five follow-up cases](milestone_validation.md) give the public
inputs, reproduction commands and limits of their comparisons. The
[independent validation cases](independent_validation.md) add target-level
Sabueso acquisition, paired LacI dates, A577I movies, PDZ2 trajectories and
NMR reporters, GCK sequence covariation and a second structural panel.
The [predictive-planning cases](predictive_planning.md) add configurable
target curation, information-based experiment choice, abundance-controlled
GRB2 interventions, diverse SH3 panels, expanded LacI date blocks and
site utility with measured resource cost.

- [Choose a discriminating measurement](../examples/plan_mechanism_measurement.py)
- [Curate target evidence through Sabueso](../examples/find_target_allostery_evidence.py)
- [Freeze and score GRB2 interventions](../examples/compare_grb2_interventions.py)
- [Resample source and target LacI dates](../examples/compare_laci_transfer_blocks.py)
- [Compare site coverage, utility and cost](../examples/compare_fast_site_methods.py)

- [PKLR intervention benchmark](../examples/evaluate_pklr_interventions.py)
- [LandscapeMT linkage handoff](../examples/check_landscape_linkage_handoff.py)
- [Hsp90 video holdout](../examples/compare_hsp90_videos.py)
- [Sabueso acquisition and replay](../examples/replay_sabueso_allostery_evidence.py)
- [Family-held-out site rankings](../examples/compare_family_holdouts.py)

Each execution receipt describes a bounded run. Structural panels use declared
pockets, reference mappings and scoring criteria. Assay replays use supplied
observations and report decisions at the tested conditions. Analytic controls
exercise known changes or gaps in evidence. Read the linked protocol and
receipt before interpreting any reported agreement as evidence for another system.

[Export method credits](../examples/cite_methods.py) for the analytical
controls and optional Aurora A kinetics. The [credit guide](scientific_credit.md)
covers per-result records and a workflow bibliography.

## Run two examples

From the repository root in the development environment, first run the BINA
and MNI-137 example. Its inputs are versioned with the replay and the results
distinguish tested selective exposure, cross-activity and unresolved evidence.
The Abl example uses the shared structures and compares accessibility, a
relay edge and complete routes within the same candidate cohort. The scripts
accept `--help` to show their input and output arguments.

```bash
allomt_demo=$(mktemp -d)
allomt_data_root=/fast_data_2/MolI/allomt/local_data

PYTHONDONTWRITEBYTECODE=1 python examples/replay_mglur2_mglur3_dose_selectivity.py \
    "$allomt_demo/selectivity.json"

PYTHONDONTWRITEBYTECODE=1 python examples/replay_ensemble_site_relay_panel.py \
    --structures "$allomt_data_root/structures" \
    --output "$allomt_demo/relay.json"
```

The replay reports are in `$allomt_demo`. Remove the
scratch directory after inspecting the results. On other hosts, use a local
data root containing the documented files and validate their checksums.
[Shared inputs and cleanup](shared_development_data.md) ·
[Abl inputs and checksum manifest](ensemble_site_relay_panel.md#replay)

## Structures, pockets and mechanical routes

Start with [two competing paths on four residues](communication_routes.md).
The [example](../examples/check_communication_routes.py) uses NetworkX.
Check how changing correlations swaps the leader, then compare two
frame sets with the same edge frequencies and different joint support.

```bash
PYTHONPATH=src python -B examples/check_communication_routes.py
```

Next compare [two branches with a shared relay](communication_flow.md).
The [five-node example](../examples/check_communication_flow.py) uses
NetworkX and NumPy. Ranking by correlation product favors branch 1.
Branch 2 carries 10/19 of the current. Equal weights give an even split.

```bash
PYTHONPATH=src python -B examples/check_communication_flow.py
```

The [DHFR case](dhfr_communication.md) compares fixed nominations against
independent light–dark growth measurements. Reproduce the
[structure screen](../examples/screen_dhfr_communication.py) and the
[growth comparison](../examples/evaluate_dhfr_communication.py) with
the two pinned inputs. The primary weighted-current score trails
unit-weight current.

| System and inputs | Workflow and evidence | Recipe |
| --- | --- | --- |
| Ethylbenzene, analytic provider-boundary control | Receives native pharmacophore features from a prepared chemical input. [Provider check](archive/first_scientific_workflow.md#provider-boundary-checks) | [Site to pharmacophore](../examples/site_to_pharmacophore.py) |
| Aurora A with and without TPX2, 1OL7 and 1OL5 | Compares remote fluctuations with bound geometry alone, stronger local springs and a mobile peptide. [Matched controls](aurora_a_partner.md) · [Execution](validation/aurora_a_partner_execution.json) | [Replay four models](../examples/replay_aurora_a_partner.py) |
| PSD-95 PDZ3, G330T, H372A and their double | Separates the measured CRIPT and T-2F preferences from sensitivity to the receptor loop, peptide coverage and explicit partner. [Mutation cycles](pdz3_partner.md) · [Execution](validation/pdz3_partner_execution.json) | [Replay both peptides](../examples/replay_pdz3_partner.py) |
| Maltose-binding protein, 1OMP, 1ANF and 3PGF | Compares the mobile sugar with geometry and reinforced contacts at distance probes. Tests whether the MCS2 epitope overlaps the sugar site. [Measurements and criteria](mbp_maltose.md) · [Execution](validation/mbp_maltose_execution.json) | [Replay maltose binding](../examples/replay_mbp_maltose.py) |
| Human A2A, NECA and mini-Gs, 2YDV and 5G53 | Compares the effect of mobile mini-Gs at two distances across the agonist site with controls matched in both copies. Keeps competition binding separate. [Results](a2a_minigs.md) · [Execution](validation/a2a_minigs_execution.json) | [Replay the protein intervention](../examples/replay_a2a_minigs.py) |
| MBP, 322Acd–278C, ruthenium and iron chelates | Produces a prediction without reading experimental widths. A separate scorer checks the committed prediction against both acceptors. [Study](mbp_probe.md) · [Execution](validation/mbp_probe_execution.json) | [Forecast](../examples/forecast_mbp_probe.py) · [Score](../examples/score_mbp_probe.py) |
| MBP, probe orientations at 322 and 278 | Tests steric access with and without maltose and bounds the width ratio for mixtures of probe and backbone motion. [Study](mbp_labels.md) · [Execution](validation/mbp_labels_execution.json) | [Replay the geometry comparison](../examples/replay_mbp_labels.py) |
| MBP, probe and backbone correlation | Integrates published Ru traces, checks the transfer efficiencies and tests whether the same correlation can explain both widths. [Study](mbp_covariance.md) · [Execution](validation/mbp_covariance_execution.json) | [Replay the correlation bounds](../examples/replay_mbp_covariance.py) |
| SthK, adenylate kinase and MBP controls | Checks both reporter positions against ligand contacts and direct springs before using any measured widths. [Study](sthk.md) · [Execution](validation/sthk_execution.json) | [Screen the reporters](../examples/screen_sthk.py) |
| HiSiaP with Neu5Ac and SBD2 with glutamine | Matches distant pairs and checks whether any observed width ratio could meet the gain and error limits at both cutoffs. [Study](remote_reporters.md) · [Execution](validation/remote_reporters_execution.json) | [Check attainable gain](../examples/forecast_remote_reporters.py) |
| All remote pairs in HiSiaP and SBD2 | Counts how many positions could distinguish a mobile ligand from reinforcement and bound geometry across both cutoffs. [Study](remote_pairs.md) · [Execution](validation/remote_pairs_execution.json) | [Scan the pairs](../examples/scan_remote_pairs.py) |
| Receptor motions in HiSiaP and SBD2 | Compares the complete responses to identical forces and measures the fraction of the squared difference along each remote distance. [Study](ligand_response.md) · [Execution](validation/ligand_response_execution.json) | [Compare the motions](../examples/compare_ligand_response.py) |
| Two reinforcement controls for the same ligand | Compares matching the total weight of the cross springs with matching the added receptor stiffness trace. [Study](trace_control.md) · [Execution](validation/trace_control_execution.json) | [Compare the controls](../examples/compare_trace_control.py) |
| TcTIM, 23 apo 1TCD pockets and two definitions of the 1SUX BTS site | Separates the best Jaccard match from overlap on both subunits. Runs offline with the recorded candidates. [Mapping and resource decisions](site_recovery_references.md) · [Execution](validation/site_recovery_references_execution.json) | [Replay both references](../examples/replay_site_recovery_references.py) |
| Glycogen phosphorylase B, GluN2A/GluN1 and earlier GluA2 and TcTIM controls | Compares whole-site and per-subunit recovery, recall and pocket size on fixed rankings. [Criterion and results](interface_site_recovery.md) · [Execution](validation/interface_site_execution.json) | [Replay the dimer comparison](../examples/replay_interface_site_recovery.py) |
| Tryptophan repressor, CAP, hemoglobin and transthyretin | Tests five minimum recall criteria on 130 fixed pockets. [Thresholds and results](subunit_recall.md) · [Execution](validation/subunit_recall_execution.json) | [Replay the four families](../examples/replay_subunit_recall.py) |
| The same four families and four prior controls | Measures the effect of using 3.5, 4 and 4.5 Å for the bound contacts. [Residues and ranks](interface_distance.md) · [Execution](validation/interface_distance_execution.json) | [Replay the contact distances](../examples/replay_interface_distance.py) |
| Transthyretin, 3TCT and 30 fixed 1F41 pockets | Compares the four deposited tafamidis positions across three distances and five recall criteria. [Symmetry and decisions](tafamidis_poses.md) · [Execution](validation/tafamidis_poses_execution.json) | [Replay the positions](../examples/replay_tafamidis_poses.py) |
| Transthyretin, 24 protein changes in 3TCT | Varies one residue and its symmetry copy at a time across four tafamidis positions. [Ser117 and Met13](ttr_protein_alternates.md) · [Execution](validation/ttr_protein_alternates_execution.json) | [Replay the protein changes](../examples/replay_ttr_protein_alternates.py) |
| *T. cruzi* TIM (TcTIM), 1TCD apo dimer and 1SUX with BTS | Maps the independently located BTS site, compares state-selective evidence, and exports four native hypothesis variants. The deposited-ligand control exposes an incomplete chemical graph. [Prepared handoff](archive/first_scientific_workflow.md#prepared-1tcd-protein-handoff) · [Ranked and empty shortlists](archive/first_scientific_workflow.md#ranked-and-empty-shortlist-handoffs) · [Execution](validation/tctim_protein_handoff_execution.json) · [Ranked execution](validation/tctim_ranked_handoff_execution.json) | [Protein handoff](../examples/replay_tctim_handoff.py) · [State ranking and mechanism](../examples/prioritize_site_states.py) |
| TcTIM, saved 1TCD ElastNetMT report | Compares pocket hypotheses and the mechanical routes to a declared functional region, including route sensitivity to node or edge changes. [Provider check](archive/first_scientific_workflow.md#provider-boundary-checks) · [Communication route recipe](archive/first_scientific_workflow.md#comparing-communication-routes-and-perturbations) · [State mechanism execution](validation/state_mechanism_execution.json) | [Compare sites](../examples/compare_site_hypotheses.py) · [Compare routes](../examples/compare_communication_routes.py) |
| TcTIM and villin | Compares fixed-route and route-family support over modeled frames. The TcTIM case also joins site availability and route support within the same frame. [Ensemble routes](archive/first_scientific_workflow.md#measuring-route-support-in-ensembles) · [Route-family execution](validation/route_family_execution.json) · [Availability execution](validation/ensemble_site_availability_execution.json) | [Compare ensemble routes](../examples/compare_ensemble_routes.py) |
| TcTIM, glucokinase (1V4T/1V4S) and PTP1B (1SUG/1T49) | Compares geometric and mechanical candidate ranking and top-ranked localization against mapped experimental sites. [Primary panel protocol](validation/design_panel.json) · [Execution](validation/design_panel_execution.json) | [Evaluate design panel](../examples/evaluate_design_panel.py) |
| Held-out recovery on caspase-7 (1K86/1SHJ), PDK2 (2BTZ/2BU7 and reference 2BU2) and SHP2 (2SHP/5EHR) | Applies frozen recovery rules to independent cases with matched background controls. [Held-out panel protocol](validation/heldout_design_panel.json) · [Execution](validation/heldout_panel_execution.json) · [Isolated installed replay](archive/first_scientific_workflow.md#isolated-installed-mvp-replay) | [Evaluate held-out panel](../examples/evaluate_design_panel.py) |
| LFA-1 (1LFA/1CQP), CDK2 (1HCL/7S7A and reference 1HCK), M2 (4MQS/4MQT) and GluA2 (6GIV/6HCC) | Tests residue-matched mechanical rankings and contact-connected distal footprints. [Residue holdout protocol](validation/residue_holdout_panel.json) · [Matched execution](validation/residue_holdout_execution.json) · [Footprint execution](validation/distal_footprint_execution.json) | [Evaluate design panel](../examples/evaluate_design_panel.py) · [Footprint recipe](archive/first_scientific_workflow.md#distal-footprints-from-detected-pockets) |
| PTP1B, LFA-1, CDK2 and M2, with APOP size diagnostics on TcTIM, glucokinase and GluA2 | Compares ESSA and mechanical APOP rankings on matched footprints and inspects the dependence of APOP shifts on site size. [Spectral execution](validation/spectral_evidence_execution.json) · [Size execution](validation/apop_size_execution.json) | [Evaluate spectral evidence](../examples/evaluate_spectral_panel.py) · [Evaluate APOP size](../examples/evaluate_apop_size.py) |
| 3LKF and fixed TopoMT pocket candidates | Optional receiving check for the provider's ESSA and ESSA2 rankings. It uses the ElastNetMT source replay and the versioned TopoMT fixture in sibling repositories. [Setup and expected rankings](METHODS_AND_TOOLS.md#receiving-fixed-3lkf-pocket-rankings) | [3LKF integration test](../tests/test_elastnetmt_3lkf_handoff.py) |
| PTP1B, apo 1SUG and BB2/BB3-bound 1T49/1T4J | Applies same-frame pocket and route criteria, passes the eligible mapped atoms into PharmacophoreMT and checks an unresolved withheld-contact case. [Workflow](ensemble_site_selection.md) · [Execution](validation/ptp1b_ensemble_site_selection_execution.json) | [Replay PTP1B](../examples/replay_ptp1b_ensemble_sites.py) |
| Glucokinase (1V4S, 3IMX, 1V4T) and SHP2 (5EHR, 6CRG, 6CRF) | Benchmarks the addition of a structural route criterion to accessibility. The real cases give equal case-level agreement and the paired analytic frames exercise disagreement and uncertainty. [Panel](ensemble_site_panel.md) · [Execution](validation/ensemble_site_panel_execution.json) | [Replay structural site panel](../examples/replay_ensemble_site_panel.py) |
| Abl, reference 2FO0 and occupied deposits 3K5V, 5MO4, 3PYY, 6NPV and 3MSS | Compares routes at experimentally occupied sites. Complete routes and a shared relay agree on the four resolved deposits. Analytic contact changes exercise distinct decisions and withheld coordinates preserve an unresolved case. [Occupied-site evidence](occupied_site_routes.md) · [Relay benchmark](ensemble_site_relay_panel.md) · [Relay execution](validation/ensemble_site_relay_panel_execution.json) | [Replay occupied sites](../examples/replay_occupied_site_routes.py) · [Replay relay benchmark](../examples/replay_ensemble_site_relay_panel.py) |
| Human M4, receptor 7TRK, ligand-bound 7TRP and IUE dictionary definition | Replays a mapped site, a fixed-frame deposited pose evaluation and a functional decision. [Design handoff](archive/first_scientific_workflow.md#replaying-an-m4-site-deposited-pose-and-functional-decision) · [Execution](validation/m4_design_handoff_execution.json) | [Replay M4 design handoff](../examples/replay_m4_design_handoff.py) |

TcTIM was also used for the early [tool pilot](archive/first_scientific_workflow.md#1tcd-tool-pilot).
The [1TCD study plan](research/1tcd_study_plan.md) separates executed observations
from approaches proposed for future work.
The state-comparison recipes also use glucokinase and PTP1B. See the
[state contrasts](validation/state_selectivity_execution.json),
[motion projections](validation/state_projection_execution.json),
[residue controls](validation/state_residue_controls_execution.json) and
[shortlist results](validation/state_design_shortlists_execution.json) for
the input pairs and acceptance criteria.

## Assays, conformational observations and design decisions

The [three-state linkage sampling case](linkage_sampling.md) uses no
molecular inputs. The [example](../examples/check_linkage_sampling.py)
compares independent draws with four runs missing the same state.
The [population sensitivity control](ensemble_linkage_sensitivity.md)
then bounds the forecast when that state's mass can vary. The
[example](../examples/check_linkage_population_bounds.py) checks an
internal maximum and a range that touches neutrality exactly.

[Compare communities of motion](../examples/compare_violin_communities.py)
on six nodes with fixed contacts. Pass `--tie-break both` to inspect
alternative partitions and `--villin` with the [saved frame](violin_communities.md#saved-villin-frame)
to compare two Gaussian network cutoffs. Add `--bibtex` to include both
AlloMT and ElastNetMT method credit in the replay.

[Assess community stability](../examples/assess_violin_consensus.py)
using a crossed panel of eight analyses. The [villin replay](violin_consensus.md#one-villin-geometry)
separates cutoff sensitivity from tie order on a single sample. Pass
`--villin "$ALLOMT_VILLIN_H5"` and optionally `--bibtex`.

[Scan single-residue perturbations](../examples/scan_violin_stiffness.py)
with `--villin "$ALLOMT_VILLIN_H5"`. Inspect the [analytical control and
villin observations](violin_stiffness.md) for changes outside the modified
springs. Use `--sensitivity` to repeat with smaller changes in stiffness.

### Stiffness test cases across conformations

Use the [input list and replay commands](conformer_stiffness.md#reproduce-the-four-molecular-cases)
with [replay_conformer_stiffness.py](../examples/replay_conformer_stiffness.py).
Each case has an expected result and a checked table.

| Case | Test |
| --- | --- |
| [Three-node path](conformer_stiffness.md#three-node-path) | Verify a correlation sign reversal without a community change. |
| [Villin](conformer_stiffness.md#villin) | Repeat the frame-zero observation on all 20 saved frames. |
| [Trp-cage](conformer_stiffness.md#trp-cage) | Preserve model identities and empty outcomes in four NMR models. |
| [PDZ2 reporters](conformer_stiffness.md#pdz2-reporters) | Count sign changes on matched models within each structure deposit. |
| [PDZ2 communities](conformer_stiffness.md#pdz2-communities) | Compare pair membership with the direct signed correlation on model 1. |

### PDZ2 trajectory sampling

Use the [sampling test cases](pdz2_sampling.md#test-cases) to check time
resets, atom identities, periodic breaks and variation across 40 runs.
The [full replay](pdz2_sampling.md#full-trajectory-replay) reads the four
archived AMBER trajectories. Recalculate the differences between free and
peptide conditions offline with the [same program](../examples/replay_pdz2_sampling.py).

```bash
python -B -S examples/replay_pdz2_sampling.py summarize devguide/validation/pdz2_sampling/runs.csv
```

Inspect the [influence of one run](pdz2_sampling.md#variation-within-and-between-runs)
before interpreting the change at the lysine side chains.

### PDZ2 motion and stiffness

Start with the [cancellation control](pdz2_motion.md#cancellation-control).
The [molecular test cases](pdz2_motion.md#test-cases) compare the lysines
under two fits and two elastic network cutoffs. Recompute the signed
condition differences from the saved runs with Python alone.

```bash
python -B -S examples/summarize_pdz2_motion.py devguide/validation/pdz2_motion
```

[Replay the communities](pdz2_motion.md#reproduce) with NetworkX on the
stored contacts or regenerate the inputs from all 40 runs. Inspect
the [pairs that change together](pdz2_motion.md#community-changes)
before interpreting a single map.

### PDZ2 validation on withheld runs

Try the [six-node example](pdz2_holdout.md#check-replication-in-a-consensus-panel)
before splitting the PDZ2 runs. The [test cases](pdz2_holdout.md#test-cases)
cover discovery-only contact selection, missing support and matched
perturbations. Recompute both summaries from the saved evidence.

```bash
python -B -S examples/summarize_pdz2_holdout.py devguide/validation/pdz2_holdout --communities
python -B -S examples/summarize_pdz2_holdout.py devguide/validation/pdz2_holdout
```

The [full replay](pdz2_holdout.md#reproduce) also regenerates the
partitions and compares Val9 with a control on the same geometry.

### PDZ2 variation within conditions

Start with a [sign reversal](pdz2_contrast.md#compare-four-maps).
The [test cases](pdz2_contrast.md#test-cases) cover pairing, contact
selection, sensitivity to tie order and a single reporter. Recompute
the comparison and the exhaustive Lys38–Lys72 counts from saved tables.

```bash
work=$(mktemp -d)
PYTHONPATH=src:examples python -B -S examples/compare_pdz2_contrast.py devguide/validation "$work/scores"
cat "$work/scores/reporter.csv"
```

See the [full replay](pdz2_contrast.md#reproduce) to rebuild the
motion and partition tables and recover each stage's bibliography.

### Other assays and conformational observations

[Compare site covariation](../examples/compare_site_coevolution.py)
across synthetic alignments. The [sequence controls](site_coevolution.md#what-the-controls-show)
isolate redundant rows and show why a shared lineage can remain
indistinguishable from a pair-specific association.

[Run CARDS](../examples/compare_cards.py) to isolate each structural
and disorder-mediated channel. The [pentalanine replay](cards.md#saved-pentalanine-replay)
uses MolSysMT for the ten backbone angles. Add `--bibtex` for method credit.

[Check CARDS sampling](../examples/check_cards_sampling.py) to distinguish
shared timing from synchrony specific to a replicate. The
[controls](cards_sampling.md#what-the-controls-show) also test how recording
cadence and a displaced pause affect the result.

[Check sampling limits](../examples/check_reporter_sampling.py)
before interpreting a change in dependence. The [study](reporter_sampling.md)
reports exact bias, coverage, false positives and detection probabilities.
Use `--bibtex` to export the method credits with Ackredit.

[Compare reporter dependence](../examples/compare_reporter_dependence.py)
in two conditions. The [four controls](reporter_dependence.md#offline-checks)
include a reversal hidden by pooling frames and an effect due to redistribution.

[Compare two-state exchange](../examples/compare_two_state_exchange.py)
from matched transition rates. The [controls](two_state_exchange.md#offline-checks)
include faster relaxation with the same stationary fraction. Add `--aurora`
to check the published rates against the populations used in their derivation.

[Separate changes in reporter fluctuations](../examples/compare_reporter_fluctuations.py)
using matched state populations and conditional moments. [Analytical results](reporter_fluctuations.md#offline-checks)
include three explanations for an unchanged mean and fourfold variance.

The [five analytical controls](../examples/compare_mechanism_controls.py)
compare equilibrium linkage with a mechanical change, fluctuations at
fixed mean, kinetics at fixed equilibrium and a null. [Run offline](ensemble_linkage.md#reproduce-the-five-controls)
or [check LandscapeMT](ensemble_linkage.md#landscapemt-handoff) with
a built provider.

Use the [three-site controls](three_site_linkage.md#test-cases) to
predict the missing triple weight and then compare all eight patterns.
The [example](../examples/compare_three_site_linkage.py) includes a
change in coupling direction and two indistinguishable bulk curves.

```bash
PYTHONPATH=src python -B -S examples/compare_three_site_linkage.py
```

| System and inputs | Workflow and evidence | Recipe |
| --- | --- | --- |
| Human M4 with LY2033298 and VU0467154 | Fixed-dose functional contrast, nine measured concentration pairs, comparison against a candidate goal and selection across iperoxo and acetylcholine. The functional-design trace includes 7TRQ. [Functional execution](validation/m4_functional_execution.json) · [Dose execution](validation/m4_functional_dose_execution.json) · [Design execution](validation/m4_functional_design_execution.json) · [Probe selectivity execution](validation/m4_functional_selectivity_execution.json) | [Fixed dose](../examples/replay_m4_functional.py) · [Dose profile](../examples/replay_m4_dose_profile.py) · [Candidate selection](../examples/replay_m4_functional_design.py) · [Probe selectivity](../examples/replay_m4_functional_selectivity.py) |
| NTSR1 with SBI-553 and mini-G readouts | Keeps paired experiment blocks and distinguishes supported mini-Gq reduction, an unresolved mini-Go criterion and a missing arm. [Paired workflow](archive/first_scientific_workflow.md#independent-ntsr1-mini-g-replay) · [Execution](validation/ntsr1_paired_functional_execution.json) | [Replay paired function](../examples/replay_ntsr1_paired_functional.py) |
| Human M4 equilibrium binding with LY2033298 | Interprets probe-specific conditional binding and reports available reciprocal closure. The conditions are documented separately from the functional assays. [Workflow](thermodynamic_coupling.md#published-m4-example) · [Execution](validation/m4_thermodynamic_execution.json) | [Replay M4 equilibrium coupling](../examples/replay_m4_thermodynamic_coupling.py) |
| Aurora A with ADP, TPX2 and phosphorylation comparisons | Interprets conditional equilibrium binding, activation-loop population changes and conformational transition or dwell-time changes using context-specific observations. [Equilibrium](thermodynamic_coupling.md) · [Population](state_populations.md) · [Kinetics](state_kinetics.md) | [Equilibrium coupling](../examples/replay_aurora_a_thermodynamic_coupling.py) · [State populations](../examples/replay_aurora_a_state_populations.py) · [State kinetics](../examples/replay_aurora_a_state_kinetics.py) |
| Aurora A, K224C/S283C reporter with TPX2 | Compares the phosphorylated apo baseline with a prediction that transfers the unphosphorylated shift. [Retrospective pilot](aurora_a_tpx2_pilot.md) · [Execution](validation/aurora_a_tpx2_pilot_execution.json) | [Score or withhold the fourth observation](../examples/replay_aurora_a_tpx2_pilot.py) |
| Aurora A, infrared and FRET readouts | Both forecasts beat their baselines and exceeded the error limits. [Fixed forecasts and rounding](aurora_a_transfer_validation.md) · [Execution](validation/aurora_a_transfer_execution.json) | [Forecast first, then score](../examples/replay_aurora_a_transfer_validation.py) |
| Aurora A, TPX2 and two catalytic assays | Compares constant increments and factors, revisits state fractions on the odds scale and examines ATP Km after scoring. [Registered point decisions](aurora_a_response_scales.md) · [Interval decisions](response_scales.md#aurora-a-regression) | [Compare scales](../examples/replay_aurora_a_response_scales.py) · [Synthetic example](response_scales.md#worked-example) |
| M4, mGluR2 and PKM2 | Tests seven forecasts against the corresponding target controls. Keeps point improvement separate from sensitivity to the reported spreads. [Errors by background](response_transfer_panel.md) | [Forecast and score](../examples/replay_response_transfer_panel.py) · [Commands](response_transfer_panel.md#reproduce-the-comparison) |
| mGluR2 with BINA | Selects declared population and kinetic objectives, combines them with functional criteria, and plans measurements for unresolved outcomes. [Conformational selection](conformational_selection.md) · [Joint selection](allosteric_selection.md) · [Measurement planning](measurement_planning.md) | [Conformational selection](../examples/replay_mglur2_conformational_selection.py) · [Joint selection](../examples/replay_mglur2_joint_selection.py) · [Plan measurements](../examples/replay_mglur2_measurement_planning.py) |
| mGluR2 versus mGluR3 with BINA and MNI-137 | Selects tested doses against explicit target and comparator criteria, with separate records for incomplete comparisons. [Workflow](dose_selectivity.md) · [Execution](validation/mglur2_mglur3_dose_selectivity_execution.json) | [Replay receptor selectivity](../examples/replay_mglur2_mglur3_dose_selectivity.py) |
| P2X4 and mGluR2, plus analytic or masked controls | Compares joint and functional-only candidate decisions using frozen references for agreement and decision coverage. [Decision panel](decision_panel.md) · [Execution](validation/joint_design_decision_panel_execution.json) | [Replay joint decision panel](../examples/replay_joint_design_decision_panel.py) |
| GABA-A and mGluR subtype pairs | Benchmarks tested-dose selectivity against target-only decisions. [Dose panel](dose_decision_panel.md) · [Execution](validation/dose_selectivity_panel_execution.json) | [Replay dose decision panel](../examples/replay_dose_selectivity_panel.py) |
| LacI, IPTG variant cycles | Separates double-mutant epistasis and direct functional improvement from preservation of the probe-only response. [Workflow](mutation_rescue.md) · [Execution](validation/laci_mutation_rescue_execution.json) | [Replay LacI mutation rescue](../examples/replay_laci_mutation_rescue.py) |
| CaSR with positive and negative modulators | Compares assayed variant sensitivity at matched pEC50 and checks unmodulated capacity separately. [Workflow](mutation_sensitivity.md) · [Execution](validation/casr_mutation_sensitivity_execution.json) | [Replay CaSR mutation sensitivity](../examples/replay_casr_mutation_sensitivity.py) |
| PKM2 with Phe, FBP and NaHS in separate assays | Compares oligomer distributions while retaining ordered exposures and the original measurement basis. Checks conditional function against a declared mixture model and uses unresolved criteria to plan measurements. The manuals identify the measured and analytic cases. [Distributions](assembly_distributions.md) · [Function](assembly_function.md) · [Exposure selection](assembly_selection.md) · [Measurement planning](measurement_planning.md#plan-measurements-for-assembly-candidates) | [Distributions](../examples/replay_pkm2_assembly_distributions.py) · [Function](../examples/replay_pkm2_assembly_function.py) · [Exposure selection](../examples/replay_pkm2_assembly_selection.py) · [Plan measurements](../examples/replay_pkm2_measurement_planning.py) |

## Regression tests and execution records

- [Decision boundaries](decision_boundaries.md) tests contact frequencies,
  reciprocal binding ratios, exposure and path order, and the difference
  between a contact mask and a correlation matrix. It includes the PDZ2
  contact replay and the molecular limits of the controls.
- The [regression suite](../tests/) covers stable result identity, control
  selections, incompatible or missing evidence and provider boundaries.
  The [mutation tests](../tests/test_functional_mutation.py) exercise synthetic
  variant contrasts, with structural traces on TcTIM and glucokinase documented
  in the [execution receipt](validation/functional_mutation_execution.json).
- The [protocol and receipt directory](validation/) records pinned inputs,
  historical software revisions and outcomes. Use the protocol and the receipt
  together when rerunning a benchmark. The [isolated install receipt](validation/mvp_isolated_execution.json)
  records a specific Linux x86-64 and Python 3.14.10 replay.
- For a targeted check from the repository root, use
  `python -m pytest --receptor=llm -p no:cacheprovider tests/test_design_workflow.py tests/test_ensemble_site_relay_panel.py tests/test_dose_selectivity.py`.
  See the [local test and compute instructions](../AGENTS.md) for broader runs.
