# AlloMT

[![MolSysSuite: Scientific Component](https://img.shields.io/badge/MolSysSuite-scientific%20component-0b7285?labelColor=24292f)](https://github.com/uibcdf/molsyssuite/blob/main/devguide/repository_badges.md#scientific-component)
[![MolSysSuite policy](https://github.com/uibcdf/allomt/actions/workflows/molsyssuite-policy.yml/badge.svg?branch=main)](https://github.com/uibcdf/allomt/actions/workflows/molsyssuite-policy.yml)
[![Python 3.11 | 3.12 | 3.13](https://img.shields.io/badge/Python-3.11%20%7C%203.12%20%7C%203.13-3776AB?logo=python&logoColor=white)](https://github.com/uibcdf/molsyssuite/blob/main/devguide/python_policy.md)
[![License](https://img.shields.io/github/license/uibcdf/allomt)](https://github.com/uibcdf/allomt/blob/main/LICENSE)

**Allostery MultiToolkit** — prediction and characterization of allosteric
mechanisms, being developed as a MolSysSuite scientific component within MolI.

[Resume development](devguide/CHECKPOINT.md) ·
[Implemented capabilities](devguide/CAPABILITIES.md) ·
[Sample cases and benchmarks](devguide/COOKBOOK.md) ·
[Scientific credit and BibTeX export](devguide/scientific_credit.md)

Use `allomt.analyze_candidate_sites` to compare geometric and mechanical
rankings, retain the original candidate selections and assess communication
routes for the leading contrast. `allomt.evaluate_site_recovery` scores their
structural recovery against independently mapped reference sites. For
interfaces, supply `required_subunits` to require one pocket to hit
each side under the same correspondence. Set `min_subunit_recall`
to require a chosen fraction of the mapped contacts on each side.
[Interface recovery and dimer comparison](devguide/interface_site_recovery.md) ·
[Four-family threshold study](devguide/subunit_recall.md) ·
[Sensitivity to the contact distance](devguide/interface_distance.md) ·
[MVP workflow and replay](devguide/archive/first_scientific_workflow.md#mvp-workflow-and-structural-evaluation)

`allomt.prioritize_matched_sites` ranks candidates with disjoint functional
selections and compares their response against pocket controls of similar
modeled size and distance. [Matched-control workflow](devguide/archive/first_scientific_workflow.md#matched-pocket-controls-and-distal-selection)

`allomt.prioritize_residue_matched_sites` compares each candidate with
distance-matched control residues from the same receptor.
[Residue-matched baseline](devguide/archive/first_scientific_workflow.md#residue-matched-mechanical-baseline)
· [Independent evaluation](devguide/archive/first_scientific_workflow.md#independent-evaluation-of-residue-matched-ranking)

`allomt.extract_distal_footprints` derives contact-connected selections from
detected pockets and retains their parent pocket identities.
[Distal footprint workflow](devguide/archive/first_scientific_workflow.md#distal-footprints-from-detected-pockets)

`allomt.assess_spectral_site_evidence` maps ESSA and mechanical APOP scans
to site selections. `allomt.combine_site_ranks` compares ranks on their
shared candidate cohort.
[Spectral evidence workflow](devguide/archive/first_scientific_workflow.md#spectral-evidence-for-prioritizing-distal-footprints)

`allomt.prioritize_apop_size_adjusted` compares mechanical APOP shifts per
internal node pair and relative to similarly sized sites.
[APOP size comparisons](devguide/archive/first_scientific_workflow.md#size-comparisons-for-mechanical-apop)

`allomt.prioritize_state_selective_sites` ranks mapped candidates by their
functional-versus-control response in a preferred state across matched
model configurations and alternative states. It can compare sites on common
modeled residues with a caller-specified coverage floor.
[State-selective site workflow](devguide/archive/first_scientific_workflow.md#prioritizing-sites-for-a-preferred-receptor-state)

`allomt.prioritize_residue_matched_state_sites` compares the change in a
candidate's functional response with the changes at the same distance-matched
control residues across states.
[Paired control workflow](devguide/archive/first_scientific_workflow.md#paired-residue-controls-across-states)

`allomt.prioritize_state_design_sites` builds separate site shortlists under
explicit score and PRS configuration requirements. Each shortlist keeps the
original preferred-receptor selections for downstream assessment.
[State design objectives](devguide/archive/first_scientific_workflow.md#shortlists-for-state-selective-design)

`allomt.explain_state_design_site` measures a site's sensitivity to individual
modeled residues and tests the same communication-node masks across states.
[State mechanism workflow](devguide/archive/first_scientific_workflow.md#explaining-a-state-selective-site)

`allomt.compare_ensemble_routes` measures how often all contacts of a fixed
route coexist in declared frame cohorts and carries incomplete coverage into
comparisons between conditions. Optional route families report coexistence
and support retained after masking individual intermediates.
[Ensemble route workflow](devguide/archive/first_scientific_workflow.md#measuring-route-support-in-ensembles)

`allomt.compare_ensemble_site_availability` joins a site observation and an
allosteric route family on the original frame axis, with coverage and optional
intermediate masks.
[Joint site and route evidence](devguide/archive/first_scientific_workflow.md#joining-site-availability-with-route-support)

`allomt.summarize_recovery_panel` reports structural recovery, rank coverage
and paired comparisons against a declared baseline.
[Held-out evaluation](devguide/archive/first_scientific_workflow.md#held-out-structural-recovery)

Use `allomt.assess_sites` to evaluate mapped mechanical responses at a functional
region for one or more candidate sites. The result retains the original receptor
selection for pharmacophore modeling. It consumes live or reopened ElastNetMT
responses on a prepared receptor. Use `allomt.prioritize_sites` to rank candidate
sites by their response at the same functional receivers and track rank changes
across model configurations. Use `allomt.compare_site_states` to measure
how the response to perturbing the same site changes at matched functional
receivers in two receptor states. `compare_site_regions` compares the same
candidate perturbations at a functional region and declared controls across
settings. Use `capture_site_features` and
`generate_site_pharmacophores` to carry the selected site into a bounded
PharmacophoreMT enumeration. `evaluate_site_poses` checks prepared ligand poses
against those hypotheses in the receptor's declared coordinate frame.
Use `assess_functional_modulation` to interpret matched functional readouts
for a declared probe and intervention, with their uncertainty and units.
Use `assess_functional_dose_profile` for measured concentration pairs with
shared controls and explicit coverage.
[Functional dose profiles](devguide/archive/first_scientific_workflow.md#assessing-a-measured-concentration-series)

Use `compare_response_scales` to test whether a probe effect transfers
between preparations. Compare a fixed increment, a factor for positive
measurements or an odds ratio for fractions. The result separates assay
matching from agreement within your error tolerance.
[Worked example and uncertainty](devguide/response_scales.md) ·
[Seven comparisons in M4, mGluR2 and PKM2](devguide/response_transfer_panel.md)

Use `select_functional_candidates` to apply a declared modulation and
intervention-only objective to measured profiles and check the contributing
evidence for each decision.
[Functional candidate selection](devguide/archive/first_scientific_workflow.md#selecting-candidates-against-a-functional-objective)

Use `select_functional_candidates_across_contexts` to require functional
effects in several assays and evaluate modulation differences where the
response scale is shared.
[Functional selectivity](devguide/archive/first_scientific_workflow.md#selecting-candidates-across-functional-contexts)

Use `assess_paired_functional_dose_profile` to compute contrasts within
independent experiments and retain the contributing blocks and controls.
[Paired functional effects](devguide/archive/first_scientific_workflow.md#assessing-paired-functional-effects-by-experiment)

Use `compare_mutation_modulation` and `assess_mutation_epistasis` to compare
assayed sequence variants, retain basal and probe changes, and link observed
substitutions to a site mechanism.
[Mutation workflow](devguide/archive/first_scientific_workflow.md#comparing-assayed-variants-and-their-double-mutant)

Use `assess_mutation_rescue` to evaluate directional recovery in an exact
double mutant and check preservation of the unmodulated probe response.
[Functional rescue and LacI replay](devguide/mutation_rescue.md)

Use `assess_mutation_sensitivity` to measure reduced modulator response in a
variant while checking preservation of unmodulated probe function.
[Functional sensitivity and CaSR replay](devguide/mutation_sensitivity.md)

Use `compare_assembly_distributions` and `compare_assembly_responses` to
quantify assembly redistribution and the effect of a preceding exposure.
[Assembly comparisons and PKM2 replay](devguide/assembly_distributions.md)

Use `assess_assembly_function` to compare functional changes with the
prediction from a declared fixed-activity assembly model.
[Assembly and functional evidence](devguide/assembly_function.md)

Use `select_assembly_candidates` to shortlist exact exposures against
assembly and optional functional requirements.
[Assembly objectives and PKM2 replay](devguide/assembly_selection.md)

Use `compare_site_motion` to compare a specified directional perturbation
with an aligned structural change at the functional region.
Use `compare_communication_routes` to compare alternative contact-supported
residue routes and test a route-specific perturbation in the model.
The [four-residue example](devguide/communication_routes.md) checks
rerouting and shows how contacts with identical frequencies can yield
opposite conclusions about the presence of an entire path.
Use `assess_communication_flow` to measure how unit current divides
among contacts between two residue representatives. In the
[five-residue example](devguide/communication_flow.md) the branch with
more current differs from the one with the largest correlation product.

[AlloMT #2](https://git.uibcdf.org/MolI/allomt/issues/2) ·
[Usage and validation](devguide/archive/first_scientific_workflow.md#using-the-site-assessment) ·
[Site prioritization](devguide/archive/first_scientific_workflow.md#prioritizing-sites-for-a-functional-region) ·
[Candidate comparison workflow](devguide/archive/first_scientific_workflow.md#comparing-candidate-sites-against-control-regions) ·
[BTS site recovery across two chains](devguide/site_recovery_references.md) ·
[Receptor-state comparison](devguide/archive/first_scientific_workflow.md#comparing-allosteric-response-across-receptor-states) ·
[Pharmacophore handoff](devguide/archive/first_scientific_workflow.md#generating-pharmacophores-from-an-assessed-site) ·
[Pose evaluation](devguide/archive/first_scientific_workflow.md#evaluating-placed-candidate-poses) ·
[Functional modulation](devguide/archive/first_scientific_workflow.md#assessing-probe-dependent-functional-modulation) ·
[Directional motion comparison](devguide/archive/first_scientific_workflow.md#comparing-a-site-perturbation-with-structural-motion) ·
[Communication routes](devguide/archive/first_scientific_workflow.md#comparing-communication-routes-and-perturbations) ·
[Provider example](examples/site_to_pharmacophore.py)

Use `compare_violin_communities` to see which atoms move together and
which residues have their backbone and side chain in different communities.
The [violin model controls](devguide/violin_communities.md) check contact
topology, edge ties and sensitivity to the elastic network cutoff.
Use `assess_violin_consensus` to [find stable groups](devguide/violin_consensus.md)
and distinguish the effects of parameters, tie order and replicate.
Use `scan_violin_stiffness` to [change springs around one residue](devguide/violin_stiffness.md)
and inspect changes in community membership and signed motion correlations
outside the affected contacts.
Use `scan_stiffness_reporters` to follow fixed signed correlations on
every conformer. The [test cases](devguide/conformer_stiffness.md) cover
villin, Trp-cage and 80 PDZ2 models with downloadable inputs and saved tables.
The [PDZ2 trajectory example](devguide/pdz2_sampling.md) checks the same
lysines in 40 simulation runs. Its [offline replay](devguide/pdz2_sampling.md#reproduce)
shows how a single run can change the sign of a distance contrast.
Use `build_motion_network` to combine signed displacement correlations
and contact frequencies across runs. In [PDZ2](devguide/pdz2_motion.md)
the lysine correlation changes while the two residues stay in separate
communities in every map.
Use `ViolinConsensus.replication` to check whether changes recur
on [withheld simulations](devguide/pdz2_holdout.md). The example also
compares each Val9 perturbation with one at a geometrically similar site.
Use `compare_pair_variation` to [compare free and peptide maps](devguide/pdz2_contrast.md)
against differences between samples of the same condition. The example
checks signed motion, magnitudes and community membership on the same pairs.

Use `assess_site_coevolution` to compare positions in a candidate site
with a functional region across homologs. [Sequence controls](devguide/site_coevolution.md)
show how redundancy and shared lineage can influence the result.

Use `analyze_cards` to measure structural and disorder-mediated correlations
between dihedral angles. The [five controls and peptide replay](devguide/cards.md)
show how to distinguish synchronized bursts from structural association.
With independent replicates, [test whether the pairing matters](devguide/cards_sampling.md)
and estimate sampling uncertainty with `assess_cards_sampling`.

Use `compare_reporter_dependence` to compare two signals within the same
conformational states. The [four controls](devguide/reporter_dependence.md)
show when a common motion can explain their apparent dependence.
[Check the sampling limits](devguide/reporter_sampling.md) before deciding
how many independent replicates to collect.

Use `decompose_reporter_fluctuations` to separate changes in state
populations, fluctuations within states and the separation of state means.
[Three explanations for the same variance change](devguide/reporter_fluctuations.md)

Use `predict_ensemble_linkage` to predict conditional state fractions and
binding cooperativity from a ligand-free distribution and state-specific
association preferences. The [five analytical controls](devguide/ensemble_linkage.md)
show how equilibrium redistribution differs from changes in fluctuations
and kinetics.

Use `predict_pairwise_triple_weight` to withhold the triply occupied
state of three distinct sites. With all eight weights,
`assess_three_site_linkage` measures how occupying one site changes the
coupling of the other two. [Seven analytical cases](devguide/three_site_linkage.md)
include a reversal and a mixture of independent binding models.

Use `compare_state_populations` to quantify a modulator-induced change in a
declared conformational population. `assemble_conformational_design_evidence`
connects the result to supplied binding and functional comparisons and
reports their context compatibility.
[Population comparison and Aurora A replay](devguide/state_populations.md) ·
[Aurora A pilot with a withheld TPX2 observation](devguide/aurora_a_tpx2_pilot.md) ·
[Two forecasts tested against published IR and FRET data](devguide/aurora_a_transfer_validation.md) ·
[Catalytic rates and the effect of ATP Km](devguide/aurora_a_response_scales.md)

Use `compare_state_kinetics` for supplied conformational transition rates and
dwell times. `attach_state_kinetics` adds the comparisons to the design report.
[Kinetic comparison and Aurora A replay](devguide/state_kinetics.md)

Use `compare_two_state_exchange` with both directions of a two-state
transition to compare stationary populations and relaxation times.
[Predict the transient from a common starting population](devguide/two_state_exchange.md)

`select_conformational_candidates` evaluates candidate evidence against
explicit requirements for a state population or its transition kinetics.
[Conformational objectives and mGluR2 replay](devguide/conformational_selection.md)

Use `select_allosteric_candidates` for a shortlist that requires both
functional and conformational effects at one declared exposure.
[Joint candidate selection and replay](devguide/allosteric_selection.md)

Use `select_allosteric_doses` to find tested modulator concentrations that
meet the target and comparison receptor requirements.
[Dose selectivity and mGluR2/mGluR3 replay](devguide/dose_selectivity.md)

Use `identify_measurement_gaps` and `plan_measurements` to turn unresolved
selection decisions into a set of proposed measurements within a budget.
[Measurement planning](devguide/measurement_planning.md)

Use `evaluate_design_decision_panel` to compare joint decisions with the
functional-only baseline at frozen candidate exposures.
[Decision panel and P2X4 replay](devguide/decision_panel.md)

Use `evaluate_dose_selectivity_panel` to validate tested-dose selectivity
against a matched target-only baseline.
[Dose selectivity panel](devguide/dose_decision_panel.md)

The design discussion spans several rounds. [The developer guide](devguide/README.md)
maintains the thirteen stated
needs, accepted objectives, component responsibilities, discussion history, open
questions and provisional architecture under
[AlloMT #3](https://git.uibcdf.org/MolI/allomt/issues/3). Objective exploration stays
broad and open to multiple allostery approaches and applications. The
[Discussions catalog](devguide/discussions.md) curates tools, functions, databases,
benchmarks and research without implying adoption or duplicating provider work.

Central admission was published in
[`adaef199`](https://github.com/uibcdf/molsyssuite/commit/adaef199b74c6da72ca43c21401c245990c70727)
under [MolSysSuite #202](https://github.com/uibcdf/molsyssuite/issues/202).
The initial source used official starter sources and `policy-v1.5.12`;
the official post-admission generator now succeeds and the automatic caller
selects published `policy-v1.6.0`. Executed source/policy gates and remaining
owner receiving are tracked in [AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1). See
[admission and bootstrap status](devguide/ADMISSION.md) for the separate evidence.

## Development

Start with the [offline restart check](devguide/CHECKPOINT.md#offline-restart-check)
to reproduce the latest response comparison from a clean checkout.
The [checkpoint](devguide/CHECKPOINT.md) links the open reviews and the
evidence behind each follow-up.

Use Python 3.14 for routine work. The compatibility target is Python 3.11–3.14;
actual qualification is recorded in [the developer guide](devguide/README.md).
The committed Conda YAMLs are bootstrap/CI fixtures with `uibcdf` and
`conda-forge` providers. Shared-workspace receiving remains tracked in
[AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1).

With the compatible development environment activated:

```bash
python -m pip install --no-deps --no-build-isolation --editable .
python -m pytest --receptor=llm
python devtools/devguide_index.py --check
ruff check .
ruff format --check .
```

Read [AGENTS.md](AGENTS.md), the synchronized
[MolSysSuite guide](MOLSYSSUITE_GUIDE.md), and
[the developer guide](devguide/README.md) before contributing.
Work is tracked through owning issues, local report queues and a permanent archive.
Canonical root integration guides remain owned by their provider repositories.

The source is licensed under [MIT](LICENSE). There is no public AlloMT package
or validated scientific predictor yet; installation above is for source development.
