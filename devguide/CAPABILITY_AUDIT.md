# Which allostery questions can AlloMT answer?

**Capability audit · 29 December 2026 · [#76](https://git.uibcdf.org/MolI/allomt/issues/76) ·
[Reviewed source bdb29a7](https://git.uibcdf.org/MolI/allomt/src/commit/bdb29a7c3f4799eec0c386b47260c8b8711de296)**

AlloMT is most useful when a researcher already has candidate sites,
matched structures, trajectories, measurements or explicit model parameters.
It can compare hypotheses, identify missing evidence and make conditional
predictions. The largest gap is deciding **which new intervention will
change a specified function, in which direction and with what uncertainty**.

Of the [23 objectives](#gap-map-for-the-research-objectives), 19 have
at least one working component. Four lack a direct workflow for the
requested task. They are target-based retrieval of reported allosteric
ligands (N03), learned allostery prediction (N06), bitopic design (N09)
and generation under state and functional constraints (P10). Of these,
N03 would also supply evidence for testing the other predictions.

**Recommendation for discussion.** Fix the five reproducible issues below.
Then test whether a proposed communication intermediate improves a blind
prediction beyond a simpler contact. Pair that experiment with a second
question about equilibrium linkage. These questions can progress with
small analytical controls and existing data. New simulations should have a
specified observable, a way to assess sampling and a result that could
change the decision. [Proposed sequence](#proposed-work-order)

## Evidence behind the decision

The [earlier audit](METHOD_AUDIT.md) counted 56 exported functions.
[The new inventory](validation/capability_audit/operations.csv) identifies
**71 scientific functions in 29 workflow rows and one attribution helper**.
All 72 have a catalogue entry and executed in the focused tests.
The other 267 exports are classes. Neither class counts nor test coverage
measure predictive accuracy.

| Question | Most informative result so far | Implication for the next decision |
| --- | --- | --- |
| Do complete paths add evidence? | In [Abl](ensemble_site_relay_panel.md), accessibility agrees with 2/4 resolved structural references. The shared Lys486–Lys527 edge and both full alternatives as a family each give 4/4. A fifth reference is unresolved. | The complete paths have zero additional correct calls here. Seek a case where the alternatives predict different outcomes. |
| Are frequent contacts sufficient for a path? | In the [four-node control](communication_routes.md), all four edges have frequency 0.5 in both ensembles. At least one complete path is present in 100% of frames in one and 0% in the other. | Keep same-frame support, missingness and model ranking separate. A graph mask tests the model. A causal claim needs an independent intervention. |
| What changes reproducibly in PDZ2? | In the [motion comparison](pdz2_contrast.md) the between-condition difference exceeds the within-condition mean in 6/6 signed and 6/6 magnitude comparisons, and 10/24 community comparisons. With fixed contacts, [0/16](pdz2_holdout.md) unanimous crystal-start changes repeat on withheld runs. | Retain the continuous maps as controls. The overlapping splits share data. A global difference cannot identify a functional relay or demonstrate equilibrium. |
| Do stronger site constraints improve discovery? | For [130 pockets across four families](subunit_recall.md#four-additional-families), top-three recovery is 3/4 under one hit per side, 3/4 at 50% recall and 1/4 at 100%. | Preserve the simple rule as a baseline. Geometry, coverage and choice of reference can change the result independently of modulation. |
| Can an observed response be transferred to a different preparation? | [Seven comparisons](response_transfer_panel.md) provide no transfer within the chosen tolerance over the entire sensitivity range. Several share controls. | Estimate paired gain and uncertainty against the target baseline before offering a signed prediction. These seven rows cannot estimate a general success rate. |
| Can one observable identify the mechanism? | [Five analytical controls](ensemble_linkage.md) separate a remote mechanical response, a population shift, altered variance, faster exchange and a null. [Three-site controls](three_site_linkage.md) yield an effective factor of 0.896 from a mixture with independent binding within each conformation. | Include rival explanations and observations that distinguish them. Higher-order coupling alone does not establish a particular microscopic mechanism. |

The [execution record](validation/capability_audit/README.md) distinguishes
checks repeated here from earlier case evidence. Of 91 test modules, 66
were selected. **754 tests passed** across two disjoint selections. The
750-test instrumented selection reached 95.06% of source statements.
The following adverse controls are additional observations outside those
tests. The review made no scientific implementation changes.

## Corrections to make first

**Follow-up on 29 December 2026.** The [regression cases](decision_boundaries.md)
now cover all five defects. The PDZ2 replay checks the previously discarded
pairs as well. The table below preserves the original audit findings.

The first two failures use valid numerical inputs. The last three expose
acceptance of inputs that lack the declared scientific meaning. Each
[archived defect record](archive/README.md) includes an executable control
and a regression selector.

| Issue | Reproduction at bdb29a7 | Consequence and guard |
| --- | --- | --- |
| [#77](https://git.uibcdf.org/MolI/allomt/issues/77) · contact threshold | Counts (1, 7) over two runs of ten frames yield 0.39999999999999997. Counts (4, 4) yield 0.4. At the inclusive threshold of 0.4 only the second retains the edge. | A route can disappear. Round the equal-run mean once and check unequal lengths and neighboring thresholds. The stored PDZ2 occupancies showed no such boundary at 0.75. Discarded pairs remain unchecked. |
| [#78](https://git.uibcdf.org/MolI/allomt/issues/78) · cycle closure | Two exact occupied/vacant Kd ratios of 1/4 at baselines of 1 µM and 10 nM produce an 8.88 × 10⁻¹⁵ kJ/mol absolute residual. With point bounds and the default zero tolerance, closure is `inconsistent`. | Preserve equal ratios under changes of scale and ligand order. Keep the experimental tolerance independent. The [M4 and Aurora A](thermodynamic_coupling.md) outcomes remain missing and unresolved respectively. |
| [#79](https://git.uibcdf.org/MolI/allomt/issues/79) · exposure order | Passing a set for a two-step exposure gives a rejected history with Python hash seed 1 and an accepted history with seed 3. | Reject ambiguous histories before comparing assemblies, selection or measurement planning. Retain repeated ordered exposures. |
| [#80](https://git.uibcdf.org/MolI/allomt/issues/80) · path order | The path 0 → 2 → 1 → 3 has support one. Its unordered node set is silently read as 0 → 1 → 2 → 3 with support zero on this interpreter. | Require an ordered path while preserving ordered iterators. Site membership alone carries no adjacency information. |
| [#81](https://git.uibcdf.org/MolI/allomt/issues/81) · contact strength | A Boolean `True` or text `"1"` becomes a perfect correlation with zero route cost. The violin comparison shares the reader. | Validate both entries before conversion. Preserve real unit correlations and paired undefined values. |

## Gap map for the research objectives

The [researcher needs](RESEARCHER_NEEDS.md) and [accepted extensions](PROPOSED_EXTENSIONS.md)
define the questions. The following is an assessment of evidence at the
reviewed revision. **Open** means no direct AlloMT workflow for the central
task was found. **Partial** means that a component of the question is
executable. A narrow operation can satisfy its own contract while the
broader objective remains partial. The [ownership map](COMPONENT_RESPONSIBILITIES.md)
applies throughout. An absent AlloMT workflow makes no claim about the
availability of an upstream library.

### Researcher needs

| Need | What can be done now | Missing outcome or decisive check |
| --- | --- | --- |
| N01 · Sites and signed modulation | Partial. [Compare and rank prepared sites](CAPABILITIES.md) and assess measured functional effects at specified probe conditions. | Starting from a target, resolve its functional context and predict the sign for a specified, unseen intervention. Test against held-out responses, including neutral and unsupported cases. |
| N02 · Mechanism and communication | Partial. [Rank and mask residue routes](communication_routes.md), evaluate route families across frames, compare communities and [perturb stiffness](violin_stiffness.md). | Test a nominated intermediate on withheld evidence. The route search uses one representative per group. Temporal direction, atom-resolved propagation and functional causation need distinct evidence. |
| N03 · Reported ligands | **Open.** [Sabueso checks](ECOSYSTEM.md#aurora-a-and-tpx2) and [curated references](site_recovery_references.md) cover specific structures. | Query by target or construct, return reported allosteric ligands with source, site, assay and disagreements, and distinguish predictions and missing coverage. Use Sabueso for retrieval. |
| N04 · Fast screening | Partial. PRS, ESSA, mechanical APOP, [matched controls and site recovery](COOKBOOK.md#structures-pockets-and-mechanical-routes) use provider results. | Compare success, coverage, ties, wall time and memory at fixed preparation and candidate budget on independent families. Separate missed detection from a ranking miss. |
| N05 · Propose and analyze MD | Partial. [Saved trajectories](pdz2_sampling.md), [CARDS](cards.md), [conditional information](reporter_dependence.md) and split comparisons address analysis. | Propose a sampling design from competing hypotheses, expected resolution and cost. Receive population uncertainty and diagnostics from LandscapeMT. Automatic execution is a separate choice. |
| N06 · ML and AI | **Open.** [Candidate resources and overlap risks](site_recovery_references.md) have been reviewed. | Define one endpoint and independent splits, then test a permitted model against simple baselines. No qualified AlloMT learned predictor or training workflow was identified. |
| N07 · External and native methods | Partial. [Tool review](METHODS_AND_TOOLS.md), native scientific comparisons and explicit use of NetworkX for graph calculations. | Demonstrate a reproducible improvement on the same eligible task and inputs. Review rights for the implementation, weights and data separately. Method credit does not imply execution of the original package. |
| N08 · Orthosteric consequences | Partial. [Remote reporters](remote_reporters.md), structural comparisons and functional contrasts capture different observables. | For the same intervention, separate local change, global stability, probe competence and loss of function. Test the joint interpretation on matched measurements. |
| N09 · Bitopic design | **Open.** Regional features and [pose assessment](CAPABILITIES.md) provide building blocks. | Test simultaneous engagement of two mapped sites, linker geometry and state compatibility, then compare functional evidence with the separate components. |
| N10 · Conformation-selective modulators | Partial. [Joint selection](allosteric_selection.md) combines supplied state, kinetic and functional criteria. | Prospectively design or screen for a chosen state and response. Evaluate an unseen candidate with separate state and functional observations. |
| N11 · Provider workflows | Partial. Molecular preparation, pockets, ENM, [pharmacophore and pose handoffs](COOKBOOK.md) and BindingMT interface contacts have examples. | Follow a library candidate from screening to a measured allosteric decision. Establish a peptide-specific workflow with PeptideMT and BindingMT. Generic docking and binding energetics remain provider work. |
| N12 · Molecular association | Partial. [Assembly fractions](assembly_distributions.md), [activity](assembly_function.md) and [selection](assembly_selection.md) preserve interventions and normalization. | Predict how a distal region changes association. Distinguish direct contacts and test multimeric and protein–nucleic-acid contexts with suitable measurements. |
| N13 · Mutations | Partial. [Mapped variant comparisons, rescue](mutation_rescue.md) and [sensitivity](mutation_sensitivity.md) interpret observed variants. | Predict improvement or deterioration for an unmeasured variant with a declared functional criterion. Reserve variants before choosing scores or thresholds. |

### Accepted extensions

| Objective | What can be done now | Missing outcome or decisive check |
| --- | --- | --- |
| P01 · Cryptic sites | Partial. [PTP1B](ensemble_site_selection.md) couples supplied TopoMT accessibility to joint route support and a feature handoff. | Measure ligandability and functional coupling independently across adequately sampled conformations. TopoMT owns detection. |
| P02 · Functional profiles | Partial. [Paired assays, dose and selectivity](dose_selectivity.md) separate intervention-only and probe-dependent responses at tested exposures. | Fit appropriate response or cooperativity models where identifiable and validate extrapolation, pathway preference and uncertainty. |
| P03 · Energetics and kinetics | Partial. [Reciprocal cycles](thermodynamic_coupling.md), [ensemble forecasts](ensemble_linkage.md), [three-site weights](three_site_linkage.md) and [two-state transients](two_state_exchange.md). | Test a hidden endpoint using independently estimated inputs. General barrier, state and rate inference requires LandscapeMT. Binding energies belong to BindingMT. |
| P04 · Epistasis, rescue and resistance | Partial. [Mutation cycles](../tests/test_functional_mutation.py) and a probe-capacity control distinguish several measured outcomes. | Separate fold or stability effects and evaluate prospective rescue or reduced sensitivity with independent outcomes. |
| P05 · Selectivity and developability | Partial. [Dose decisions](dose_decision_panel.md) and state objectives can include multiple targets or contexts. | Connect chemical quality, exposure, permeability and interference constraints with tested selectivity through qualified providers. |
| P06 · Next measurements | Partial. [Budgeted planning](measurement_planning.md) maximizes coverage of outstanding criteria for supplied proposals. | Rank actions by expected reduction in decision uncertainty or ability to distinguish mechanisms. Benchmark gain per cost against coverage alone. |
| P07 · Validation | Partial. [Frozen decisions](decision_panel.md), negative controls, paired coverage, site recovery and withheld runs retain failures and abstentions. | Reserve independent family, construct or scaffold groups before selection. Quantify calibration, uncertainty in gain, cost and behavior outside the intended domain. |
| P08 · Dynamics and conditions | Partial. [Variance decomposition](reporter_fluctuations.md), [sampling controls](reporter_sampling.md), [dihedral dynamics](cards_sampling.md), sequence covariation and [motion communities](violin_communities.md) address different mechanisms. | Establish condition-specific effects with replicate support, common-state controls and an independent readout. The saved pentalanine data lack variation in both disorder labels on common frames. |
| P09 · Other modalities | Partial. [Peptide and protein partners](partner_comparisons.md) and assembly experiments exercise part of the association question. | Test covalent versus reversible, macrocyclic or stabilizing interventions with explicit chemical states. Distinguish direct engagement from a distal mechanism. |
| P10 · Generative research | **Open.** Existing selection criteria can evaluate some supplied evidence. | Generate candidates under declared constraints and score against independent physical and functional criteria with known data rights and overlap. |

## Engineering and evidence priorities

- **Make the decision reproducible.** Treat the [operation list](validation/capability_audit/operations.csv)
  as a snapshot. A lightweight catalogue check could flag missing or stale
  function names. Of 72 functions, 69 have a direct call in the example
  scripts under the documented search. The three without one have
  [motion](../tests/test_site_motion.py), [ranking](../tests/test_site_prioritization.py)
  and [epistasis](../tests/test_functional_mutation.py) tests.
  `prioritize_sites` is also called by [region comparison](../src/allomt/site_regions.py).
  Add short usage examples when these workflows next change.
- **Protect study independence.** Reuse the existing cases as controls.
  Record which observations were seen during selection, which share a
  preparation or source, and which are genuinely withheld. Record the
  baseline, margin, ties, exclusions, cost and all failed or unresolved
  calls before aggregating. Verify that the selected comparison can
  actually achieve its required gain, as shown by the
  [MBP forecast](mbp_probe.md). Preserve the [#41 mask](pending_proposals/aurora_a_partner.md#r15-pause).
- **Preserve provenance.** The [Ackredit tests](../tests/test_method_credit.py)
  exercise method, data and software credit. For each new published method
  verify the original source, credit executed branches and test exclusions
  using the [credit guide](scientific_credit.md). For example, an
  alternative-route criterion can credit WISP while NetworkX performs
  the search. Document each new test case and its limits.
- **Check execution boundaries.** The optional [LandscapeMT example](ensemble_linkage.md#landscapemt-handoff)
  stopped at the missing native extension in the local setup. Recheck
  with a built provider before relying on its populations. The local
  [validation selection](validation/capability_audit/README.md) used a
  different PytestReceptor version from the bootstrap pins.
  [Hosted qualification and installation](ADMISSION.md) remain under
  [#1](https://git.uibcdf.org/MolI/allomt/issues/1). Keep the release
  decision separate from local source checks.

## Proposed work order

These are recommendations under [#3](https://git.uibcdf.org/MolI/allomt/issues/3).
The accepted objectives stay open. No new backend, data acquisition or
simulation campaign is selected by this audit.

1. **Repair edge inclusion and reciprocal closure, then validate input meaning.**
   Start with #77 and #78 since valid inputs change categorical answers.
   Close #79–#81 with guards for ordered axes and numerical correlations.
   Replay the affected examples and record any changed decision. These
   checks need no new molecular data.
2. **Test the value of an intermediate (N02, P07).** Use the four-node
   example and Abl as development controls. Choose a prospective observable
   that can distinguish two alternatives with a shared terminal edge.
   Compare current path and mask scores with proximity, degree, the
   common edge and a distributed-flow alternative. Freeze endpoints,
   matched decoys, contact rule, scoring, independent split and minimum
   useful gain before opening the held-out labels. Keep all frames from
   one replicate on the same side of the split. Compare predictions with
   an independently defined structural observation, such as a remote
   reporter change, at matched coverage. A label calculated from the very
   contacts being scored would make this comparison circular. Require
   independent perturbation and functional data
   for a claim about transmission. A tie or an unattainable gain is
   informative and should end that comparison.
3. **Test another mechanism cheaply (P03, P08, N05).** In parallel with
   finding independent route evidence, use a known distribution, independent
   samples and a trapped sample. Test whether occupancy uncertainty detects
   inadequate sampling and how it affects predicted linkage. Once the
   [LandscapeMT check](ensemble_linkage.md#landscapemt-handoff) works,
   compare estimates to known truth, including unassigned mass. A later
   molecular test needs a conditional binding measurement held out from
   estimation of the state preferences.
4. **Build a reusable evidence workflow (N03, N01, P02, P07).** Start from
   previously documented observations with stable target, construct, site,
   ligand, assay, condition, sign and source. Exercise Sabueso retrieval
   separately from interpretation. Include a conflicting report and a
   missing record. Use this evidence to compare response forecasts with
   simple baselines and paired uncertainty. Never turn silence into a
   negative label.
5. **Expand prediction and design where evidence permits.** Compare a fast
   site baseline with another method on independent groups before choosing
   learned models. Add prospective mutation, association, peptide, bitopic
   or generative studies as suitable endpoints and provider contracts become
   available. Use the [simulation budget](simulation_budget.md) when a
   missing observable actually requires trajectories. Small size and
   implicit solvent alone do not establish feasibility.
