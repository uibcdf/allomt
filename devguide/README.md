# AlloMT developer guide

**[Resume from the development checkpoint](CHECKPOINT.md#pause-on-2-january-2027)**
for the tested source, completed cases, open evidence gates and shared
data. The [offline restart check](CHECKPOINT.md#offline-restart-check)
uses the checkout to replay current cooperativity and kinetic controls.
Start with [three first-use workflows](getting_started_cases.md) or
find an operation in the [capability catalogue](CAPABILITIES.md) and a
worked case in the [Cookbook](COOKBOOK.md).

The [roadmap](ROADMAP.md#current-scientific-priorities) covers the scientific
programme. The [R22 project audit](PROJECT_AUDIT.md) and the
[December capability audit](CAPABILITY_AUDIT.md) preserve the evidence
and objective gaps as assessed at their respective revisions.
The [method audit](METHOD_AUDIT.md) and [simulation budget](simulation_budget.md)
describe the shift toward testing different mechanisms with independent data.

The [interface recovery guide](interface_site_recovery.md) shows
how to require a pocket to cover every subunit and compare the result
with whole-site Jaccard. The [offline replay](interface_site_recovery.md#reproduce)
includes two new dimers, GluA2 and both [TcTIM definitions](site_recovery_references.md).
The [four-family study](subunit_recall.md) compares five minimum
recall rules on the same pockets and keeps the one-hit default.
The [contact distance study](interface_distance.md) explains why the
transthyretin decision changes between 3.5 and 4.5 Å.
The [tafamidis comparison](tafamidis_poses.md) separates alternate
ligand positions from coincident copies in the 3TCT assembly.
The [protein comparison](ttr_protein_alternates.md) shows how
Ser117 can leave only two reference residues and Met13 can produce
a tie across the top-three cutoff.
The separate [paired-replicate proposal](ROADMAP.md#next-scientific-questions)
concerns uncertainty in the improvement over a control.
[Pending proposals](pending_proposals/README.md) · [Pending bugs](pending_bugs/README.md)

The [partner comparison guide](partner_comparisons.md) explains how to
check spatial separation, mechanical specificity and experimental agreement.
The [Aurora A peptide comparison](aurora_a_partner.md) separates the
effect of the bound kinase coordinates from the mechanical effect of
adding TPX2. See the [six provider checks](ECOSYSTEM.md#aurora-a-and-tpx2)
for molecular identities, interfaces, networks, chemistry and inspection.
The [PDZ3 comparison](pdz3_partner.md) separates the measured binding
preferences of four variants from the effects of adding a peptide,
matching atom coverage and changing loop coordinates.
The [maltose comparison](mbp_maltose.md) tests projected distance
fluctuations against labelled distance distributions and maps a separate
antibody binding measurement to the receptor surface.
In [A2A with mini-Gs](a2a_minigs.md), the agonist and protein sites
are spatially separate. Binding affinity changes while the model
response falls below the matched median in both crystal copies.
The [held-out MBP probe test](mbp_probe.md) separates the forecast from
the experimental readings. It shows how to check the largest possible
improvement over simpler models before consulting the measurement.
The [follow-up on probe mobility](mbp_labels.md) tests why the widths
were underestimated. Steric filtering changes the prediction, and
the measured broadening remains beyond the range of the tested models.
The [correlation study](mbp_covariance.md) compares the published
ruthenium distance distributions with the two fitted widths. It
shows how to test whether one correlation could explain both states.
The [SthK screen](sthk.md) checks whether a different receptor
can test the prediction. A direct connection to the nucleotide
rules out the proposed remote pair even across subunits.
The [HiSiaP and SBD2 comparison](remote_reporters.md) finds three
distant pairs where adding the ligand and reinforcing the receptor
give predictions too close to meet the required gain.
The [all-pairs scan](remote_pairs.md) tests whether changing positions
could distinguish those models on the same structures.
The [response comparison](ligand_response.md) shows how much of the
difference in receptor motion appears along a single distance.
The [stiffness control](trace_control.md) separates differences
of response size and direction when reinforcement strength changes.

The [Aurora A application pilot](aurora_a_tpx2_pilot.md) compares two
predictions for a published loop population and shows how to repeat the
calculation with the observation withheld. The [follow-up](aurora_a_transfer_validation.md)
checks fixed predictions against two additional reporters. The
[rate comparison](aurora_a_response_scales.md) explains why the absolute
and relative changes in activity can lead to different conclusions.
Use [response scales](response_scales.md) to compare those hypotheses
on another pair of preparations. The [M4, mGluR2 and PKM2 replay](response_transfer_panel.md)
shows when a small prediction error still loses to the target control.

[Issue tracking](ISSUE_TRACKING.md) records the internal tracker,
GitHub issue mappings and recovery status.

[Shared development data](shared_development_data.md) records where Ixtlilton
contributors can reuse the same verified structures, benchmark inputs and
retained replay artifacts from any checkout.

## Implemented workflows and evidence

[Credit the methods and data used in a calculation](scientific_credit.md)
and export a combined bibliography with Ackredit.

[Compare communities of motion](violin_communities.md) with a contact-only
control and inspect split residues. The [violin model review](research/violin_model.md)
describes the kinase studies behind the analysis.
[Check community stability](violin_consensus.md) across settings,
tie orders and replicates and inspect which changes agree in direction.
[Perturb one residue at a time](violin_stiffness.md) and compare
membership changes with the underlying signed correlations.
[Test the same intervention across conformations](conformer_stiffness.md)
on villin, Trp-cage and PDZ2. Check the input hashes and expected outcomes
against the example and evidence tables.
[Check PDZ2 sampling](pdz2_sampling.md) before comparing the two lysine
distances across the free and peptide conditions in molecular dynamics.
[Build motion networks](pdz2_motion.md) from the same runs. Compare
signed displacements, the response to changing stiffness at Val9 and
the community maps at fixed contacts.
[Withhold complete runs](pdz2_holdout.md) to test which changes recur
and compare the effect of perturbing Val9 against other residues.
[Compare within-condition variation with the peptide contrast](pdz2_contrast.md)
before and after assigning communities. Replay all 84 comparisons
from portable tables.

[Compare candidate and functional sites across homologs](site_coevolution.md)
to examine covariation in sequences.

[Measure dihedral coupling with CARDS](cards.md) using periodic cores
and complete intervals between transitions. Inspect the coverage of
the four channels on synthetic traces and a saved peptide trajectory.
[Check CARDS sampling](cards_sampling.md) across independent replicates
using whole-trajectory permutations and bootstrap resampling.

[Compare dependence between reporters](reporter_dependence.md) with
and without conditioning on a shared state. Check the role of state
frequencies and test whole blocks under explicit exchangeability assumptions.
[Check sampling limits](reporter_sampling.md) for sparse states, repeated
frames and small numbers of independent pairs.

[Compare two-state exchange](two_state_exchange.md) from forward and
reverse rates. Check whether an intervention changes the stationary
population, the relaxation time or both, then compare the transient.

[Decompose a change in reporter variance](reporter_fluctuations.md)
into state redistribution, fluctuations within states and differences
between state means. The offline example includes cancelling changes.

[Predict equilibrium linkage](ensemble_linkage.md) from state-specific
preferences. Run the five analytical controls offline and compare their
observable changes before choosing a molecular system.
[Test three-site linkage](three_site_linkage.md) against a pairwise
prediction. Check why an effective interaction can arise from mixing
two independent binding models.

The installed MVP replay reproduced the 1TCD/1SUX handoff controls and the
three held-out cases in a fresh Linux x86-64 Conda prefix with Python 3.14.10.
The receipt identifies the wheel set and the exact dependency closure. The
independent M4 replay reproduced a fixed-dose functional contrast alongside
mapped site and communication evidence. It preserved unresolved direction and
rejected a variant comparison on incompatible scales. The measured dose
profile extends that assay check to nine explicit concentration pairs with
shared controls and simultaneous uncertainty. Functional selection compares
two measured M4 interventions against declared criteria and links each
decision to its site and mechanical evidence. The two-probe replay applies
requirements in both iperoxo and acetylcholine assays on their own scales.
The paired NTSR1 replay retains independent experiment effects and explains
the supported mini-Gq reduction, the unresolved mini-Go criterion and the
missing arm for net modulation.
[MVP closure work plan](ROADMAP.md#mvp-closure-work-plan) ·
[Isolated replay evidence](archive/first_scientific_workflow.md#isolated-installed-mvp-replay) ·
[M4 functional replay](archive/first_scientific_workflow.md#independent-m4-functional-replay)

The M4 design handoff reproduces a deposited ligand's mapped site, fixed-frame
pose evaluation and functional decision. The technical MVP review traces all
six acceptance cases to installed evidence. The first P03 operation composes
conditional equilibrium binding observations and records the strength and
uncertainty of the coupling and the status of reciprocal closure.
[M4 design handoff](validation/m4_design_handoff_execution.json) ·
[Equilibrium coupling](thermodynamic_coupling.md)

The population operation in P03 compares supplied conformational populations and
connects affinity and functional evidence for the same design question. The
replay uses both published Aurora A activation-loop populations with and
without TPX2. [Conformational population shifts](state_populations.md)

The kinetic operation compares supplied conformational rates and dwell times.
The Aurora A phosphorylation replay links both transition directions and the
mean active-state dwell time to the population evidence.
[Conformational kinetics](state_kinetics.md)

The first P05 conformational objective selects candidate exposures using
matched state-population and kinetic intervals. Its mGluR2 replay validates
the distinction between a definite failure and an unresolved estimate.
[Conformational candidate selection](conformational_selection.md)

The joint selection uses both functional and conformational goals at a declared
exposure. Its mGluR2 replay exercises mismatched biological preparations and
concentrations. [Joint candidate selection](allosteric_selection.md)

The dose selectivity operation finds measured concentrations that satisfy the
target and comparison receptor criteria. The BINA and MNI-137 replays exercise
selective activity, cross-activity and incomplete evidence.
[Dose selectivity](dose_selectivity.md)

P06 measurement planning uses unresolved criteria and declared costs to
select measurements under a budget. Its BINA replays exercise a masked
comparator readout and two complementary target requirements.
[Measurement planning](measurement_planning.md)

The first P07 decision panel compares joint and functional-only decisions
with published P2X4 readouts and abstention controls. Its summaries show both
decision coverage and agreement with resolved references.
[Design decision panel](decision_panel.md)

The tested-dose panel compares selectivity with the same target criteria
and preserves incomplete comparator evidence. It uses published GABA-A
subtype data and the prior mGluR replays.
[Dose selectivity panel](dose_decision_panel.md)

The P04 mutation rescue operation compares an affected single mutant and its
double against a shared functional reference. The LacI replay distinguishes
epistasis, direct improvement and preservation of the unmodulated response.
[Functional mutation rescue](mutation_rescue.md)

The CaSR mutation sensitivity replay evaluates a positive and a negative
modulator using matched pEC50 estimates and a separate unmodulated capacity
check. [Functional mutation sensitivity](mutation_sensitivity.md)

The first N12/P09 assembly operation compares matched distributions and
conditional responses across ordered exposures. The PKM2 replay retains the
native-MS signal basis and evaluates added Phe with and without prior FBP.
[Assembly distributions](assembly_distributions.md)

The assembly function assessment tests a fixed-activity mixture model
against matched function and retains independently usable mismatched
observations. [Assembly and functional evidence](assembly_function.md)

The assembly selector checks exact candidate exposures and their uncertainty
against declared assembly and functional requirements.
[Assembly objectives and PKM2 replay](assembly_selection.md)

The P06 planner now requests assembly and functional observations for
unresolved assembly selections while retaining ordered exposure histories.
[Assembly measurement planning](measurement_planning.md#plan-measurements-for-assembly-candidates)

The P01/P08 site selector checks pocket accessibility and same-frame
allosteric route evidence under explicit coverage and support criteria.
The PTP1B replay carries an eligible TopoMT footprint into PharmacophoreMT.
[State-dependent pocket selection](ensemble_site_selection.md)

The paired pocket decision panel compares the same accessibility evidence
with or without a same-frame route criterion. Its GCK and SHP2 replay and
analytic controls report where the decisions agree or diverge.
[State-dependent pocket decision benchmark](ensemble_site_panel.md)

The occupied-site panel uses matched Abl myristoyl-pocket occupancy and an
independently described change in helix geometry. It shows where the added
route requirement separates reference outcomes.
[Route discrimination among occupied sites](occupied_site_routes.md)

The relay panel compares complete routes with their shared terminal edge on
the same Abl evidence. The contact controls distinguish redundancy, complete
route loss and missing observations.
[Complete-route and relay comparison](ensemble_site_relay_panel.md)

AlloMT #2 delivered an integrated design workflow and a structural evaluation
panel. `analyze_candidate_sites` compares the same pockets by native geometry,
functional PRS and contrast against controls, then evaluates communication for
the leading candidate. `evaluate_site_recovery` checks the rankings against
independently mapped reference sites. The design workflow retains the original
selection for PharmacophoreMT. `assess_sites` produces mapped mechanical evidence.
`prioritize_matched_sites` applies an explicit distal selection and compares
functional response against pockets with similar modeled size and distance.
`prioritize_sites` ranks candidates at common functional receivers and reports
which ranks vary across elastic-network settings.
`compare_site_regions` tests whether that response is stronger at the declared
functional region than at control regions across the same configurations.
`compare_site_states` compares normalized site-to-functional-region PRS for
matched receptors using ElastNetMT numerical results.
`assess_functional_modulation` estimates how an intervention changes the
response to a declared probe using four matched functional readouts.
`assess_functional_dose_profile` applies that comparison across measured
concentration pairs with their shared observations.
`select_functional_candidates` evaluates those dose profiles against
required functional ranges at exact concentrations.
`select_functional_candidates_across_contexts` adds joint acceptance of
context objectives and optional contrasts on a common calibrated scale.
`assess_paired_functional_dose_profile` supplies per-experiment contrasts
for those objectives, with matched-arm and uncertainty evidence.
`compare_site_motion` compares an ElastNetMT force response with an aligned
structural change at atom-matched functional receivers.
`compare_communication_routes` combines mapped contacts and correlations to
compare residue routes across models and test route-specific node masking.
[Follow two alternatives](communication_routes.md) through graph search,
simultaneous contacts and comparison with a simpler structural criterion.
`capture_site_features` and `generate_site_pharmacophores` preserve that site
through feature capture and bounded hypothesis enumeration. `evaluate_site_poses`
links the ligand pose evaluation to the same site and records the hypothesis
coverage. PharmacophoreMT owns pharmacophore modeling and screening, and
BindingMT owns binding modeling and affinity. 1TCD supplies reference inputs
and provider results for verification.
[R07 direction](DESIGN_DISCUSSION.md#r07--tools-for-pharmacophore-guided-allosteric-design-2026-11-29) ·
[R08 ownership](DESIGN_DISCUSSION.md#r08--allosteric-comparisons-and-provider-ownership-2026-11-30) ·
[First development increment](archive/first_scientific_workflow.md) ·
[Implementation milestones](ROADMAP.md#implementation-milestones) ·
[MVP workflow and replay](archive/first_scientific_workflow.md#mvp-workflow-and-structural-evaluation) ·
[Matched pocket controls](archive/first_scientific_workflow.md#matched-pocket-controls-and-distal-selection) ·
[1TCD reference protocol](research/1tcd_study_plan.md)

## Design records

The design documents record researcher needs, interpretations, proposals,
confirmed agreements and open questions. Repository code, documentation and
issue records use English.

| Document | Purpose |
| --- | --- |
| [Scientific objectives](OBJECTIVES.md) | Current R03 agreement: broad accepted scope, multiple approaches and continued exploration. |
| [Researcher needs](RESEARCHER_NEEDS.md) | Faithful inventory N01–N13; ordering does not imply priority. |
| [Component responsibilities](COMPONENT_RESPONSIBILITIES.md) | Delegated operations and AlloMT science; TopoMT, BindingMT, ElastNetMT and LandscapeMT coordination. |
| [Discussion history](DESIGN_DISCUSSION.md) | Dated rounds, source of statements, agreements and significant revisions. |
| [Open questions](DESIGN_QUESTIONS.md) | Unresolved scientific/product questions for later rounds. |
| [Coverage audit](DESIGN_AUDIT.md) | Traceability of all thirteen needs, R02 corrections and the R03 second revision. |
| [Accepted extensions](PROPOSED_EXTENSIONS.md) | P01–P10, accepted in R03; historical filename retained, provider work allocated. |
| [Methods and tools](METHODS_AND_TOOLS.md) | Established approaches and fourteen source-level tool/license profiles. |
| [1TCD allostery study plan](research/1tcd_study_plan.md) | Reference system, comparison criteria and validation opportunities. |
| [Research landscape](RESEARCH_LANDSCAPE.md) | Recent developments through 2026-11-15 and their potential implications. |
| [Research references](RESEARCH_REFERENCES.md) | Primary sources, publication types and the immutable tool snapshot. |
| [Architecture notes](ARCHITECTURE.md) | Provisional implications and possible workflows, awaiting negotiation. |
| [Scientific scope](SCIENTIFIC_SCOPE.md) | Current product vision, inherited obligations and implementation boundary. |
| [Ecosystem map](ECOSYSTEM.md) | Component responsibilities and integration ownership. |
| [Roadmap notes](ROADMAP.md) | Tool-development priorities, component foundation and later integration. |
| [Discussions upkeep](discussions.md) | Live scientific resource/function catalog, intake forms, triage and evidence/decision routing. |
| [Catalog routing index](discussions/catalog.json) | Thin machine-readable pointers to authoritative resource conversations. |

Start with accepted objectives, needs, responsibilities and the discussion history.
Use the methods/research and live catalog to continue broad exploration.
Update the relevant documents together as the design evolves.
[AlloMT #3](https://git.uibcdf.org/MolI/allomt/issues/3)

AlloMT #1 tracks the repository foundation and MolSysSuite #202 records central
admission. The first scientific increment closed under AlloMT #2.
[AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1) ·
[MolSysSuite #202](https://github.com/uibcdf/molsyssuite/issues/202) ·
[AlloMT #2](https://git.uibcdf.org/MolI/allomt/issues/2)

The [reporting protocol](reporting_protocol.md) connects the
[pending bugs](pending_bugs/README.md), [pending proposals](pending_proposals/README.md),
[archive](archive/README.md) and [report template](templates/report.md).
Run `python devtools/devguide_index.py --check` to validate the offline lifecycle.
Read [admission and bootstrap status](ADMISSION.md) for source provenance,
executed qualification and outstanding gates. Source preparation, accepted member
admission, scientific qualification and public package availability remain distinct.
