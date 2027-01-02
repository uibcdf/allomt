# Design discussion history

**Current status** — Comparing methods across mechanisms and computing budgets.
**Owning issue:** [AlloMT #3](https://git.uibcdf.org/MolI/allomt/issues/3).

This is a living record of the negotiation. The current needs are maintained in
[RESEARCHER_NEEDS.md](RESEARCHER_NEEDS.md), open questions in
[DESIGN_QUESTIONS.md](DESIGN_QUESTIONS.md), and architectural interpretations in
[ARCHITECTURE.md](ARCHITECTURE.md). The history explains how those documents evolve.

## Statement status

- **Researcher-stated need:** an outcome or constraint requested by the researcher.
- **Assistant interpretation:** an attempted understanding, awaiting confirmation
  wherever it goes beyond the researcher's words.
- **Proposal:** a possible design, method, priority or implementation choice.
- **Confirmed agreement:** a decision explicitly established in the discussion.
- **Open question:** a point that remains unresolved.

A requested scientific outcome does not by itself select its method, assert
feasibility for every input, or establish an implementation deadline. Priorities
are recorded only when negotiated. Source capability and validation keep their
own evidence in the relevant implementation issues.

## R01 — Researcher vision and discussion process, 2026-11-15

### Researcher statements

Diego supplied the thirteen needs recorded as N01–N13. They cover discovery and
functional prediction, reported knowledge, mechanism/path characterization,
rapid elastic-network methods, simulation experiments and information theory,
ML/AI, permissive third-party tools and stronger native algorithms, orthosteric
function/structure relationships, bifunctional and conformation-selective
ligands, ecosystem workflows, assembly modulation including DNA/RNA, and
mutation effects on known allostery.

Diego then requested a maintained set of developer-guide documents capturing the
design being negotiated. Several rounds are expected, and the present phase is
understanding the researcher's needs. These instructions govern this design work.

### Confirmed process agreements

- G01: The current phase is researcher-needs elicitation.
- G02: The design will be discussed over several rounds.
- G03: The relevant developer-guide documents will accumulate and improve as the
  discussion progresses, preserving needs, proposals, questions and agreements.

### Assistant interpretations awaiting discussion

- I01: A scientific context may need to describe a molecular system/assembly and
  its functional reference, rather than assuming every workflow is a single
  isolated enzyme. This follows from N01, N10 and N12; no class hierarchy is chosen.
- I02: Modulation direction may need a declared intervention, reference and
  functional observable. How the user supplies these or AlloMT proposes them is
  open, as is the handling of unsupported predictions (N01, N08, N10, N12, N13).
- I03: Knowledge retrieval, discovery, characterization, design and simulation
  analysis may be independently useful operations with several composable entry
  points (N01–N13). Workflow boundaries and public API remain open.
- I04: Communication paths may need resolution and uncertainty qualifications,
  and possibly multiple paths rather than one forced answer (N02, N05).
- I05: Backend-independent scientific questions could let native methods be
  compared with and eventually replace selected third-party implementations
  while retaining method-specific meaning (N04, N06, N07).

These interpretations are not confirmed product/architecture decisions.

### Still open after R01

The first scientific workflow, representative target, modulation semantics,
result contracts, numerical methods, ML models, third-party providers, source
layout, public API, performance targets and delivery priorities remain open.
No scientific algorithms or integrations were implemented during this round.

### Document changes in this round

- Captured N01–N13 without treating their order as priority.
- Added the discussion history, question register and provisional architecture
  notes; reconciled the scientific scope and reading path with the expanded vision.
- Kept [AlloMT #2](https://github.com/uibcdf/allomt/issues/2) for the later first
  bounded workflow; this elicitation does not mark its contract selected.

## R02 — Coverage audit, methods and research-informed possibilities, 2026-11-15

### Researcher request

Diego asked whether the documents captured every proposal, requested corrections
and improvements, and asked for possible overlooked objectives/functions informed
by traditional methods and recent allostery/pharmacological-design research.

### Coverage findings and corrections

[The audit](DESIGN_AUDIT.md) finds all thirteen explicit needs represented.
It strengthens N07's permissive-license wording to the requested initial selection
criterion and restores N13's broader improve/worsen meaning. The need to compare
orthosteric function/structure is preserved without assuming allostery necessarily
damages the site. Other scientific distinctions are clarified in the audit and
questions; no new function is counted as implemented.

### Recovered earlier assistant proposals

- I06: Public scientific operations, method implementations and traceable results
  were previously suggested as conceptual views. They are now explicit; no module
  tree, API or result schema follows automatically from them.
- I07: Contrasting hypotheses against computational/experimental references was
  an earlier proposed objective. It was too implicit and is now explicit in P07.

I06/I07 remain assistant proposals, not confirmed architecture or additional
researcher-stated requirements. I01–I05 keep their original status.

### Research and new proposals

[Methods/tools](METHODS_AND_TOOLS.md) compares established approaches and
fourteen repository/license snapshots. [The landscape](RESEARCH_LANDSCAPE.md)
discusses recent work through 2026-11-15, including peer-reviewed 2026 studies
and distinctly labeled preprint/software sources. The bibliography records
29 primary paper/documentation references. This was source inspection and a
targeted scoping review; no package/model installation or scientific benchmark ran.

[P01–P10](PROPOSED_EXTENSIONS.md) propose cryptic-pocket assessment, richer
functional profiles, quantitative coupling, mutation/rescue/resistance analysis,
selectivity/developability, informative experiments, calibrated comparisons,
dynamic/conditional mechanisms, other interventions and generative workflows.
All remain proposed. Their discussion order is a recommendation, not agreed
delivery priority. Scientific relevance, license suitability and runtime
qualification are kept separate.

### Agreement status and next discussion

The confirmed process G01–G03 continues. No scientific architecture, algorithm,
backend, public API, model, benchmark or first workflow has been agreed in R02.
Questions Q01–Q10 are refined; Q11/Q12 capture evaluation and proposal-scope choices.
Later rounds can accept, revise or reject these possibilities using concrete cases.

## R03 — Accepted breadth, ecosystem ownership and resource curation, 2026-11-15

### Researcher directions

Diego accepts all P01–P10 objectives and the surveyed traditional method
families. He requires coordination with other MolSysSuite components rather
than duplicating their functions: cryptic-pocket detection belongs to TopoMT,
binding-energy estimation/calculation to BindingMT, reusable ENM work to
ElastNetMT, and landscape-related work must include the new LandscapeMT.

He explicitly rejects narrowing objective exploration to a first workflow now.
AlloMT must be versatile and powerful, accommodate multiple conceptual approaches
to allostery and pharmacological design, and remain open to further applications.
He also requests a Discussions mechanism for tools, functions, databases,
benchmarks and other resources of interest.

### Confirmed agreements

- G04: P01–P10 are accepted scientific objectives. The surveyed traditional
  method families are relevant approaches to explore. Specific software/model
  adoption, feasibility and executed qualification remain separate decisions.
- G05: Reusable operations retain their component ownership. AlloMT contributes
  allostery-specific science, interpretation and composition; an accepted goal
  does not transfer pocket, binding, ENM or landscape engines into AlloMT.
- G06: Continue broad, open-ended objective exploration. No first example,
  mandatory conceptual framework or single pipeline limits the product scope.
- G07: Begin a maintained resource/function catalog in GitHub Discussions, with
  sources, ownership, assessment and adoption distinguished.

G01–G03 continue. The earlier R02 recommendation to concentrate discussion on a
small initial group of objectives is superseded by G06. AlloMT #2 remains a
future implementation increment, not a prerequisite for exploring objectives.

### Revision and coordination

[OBJECTIVES.md](OBJECTIVES.md) records the current agreement;
[COMPONENT_RESPONSIBILITIES.md](COMPONENT_RESPONSIBILITIES.md) allocates reusable
operations and distinguishes state-transition paths from atom/residue
communication, and conformational FELs from binding energies. The detailed
P01–P10 register retains stable IDs and its historical filename.

LandscapeMT coordination has an owning issue,
[LandscapeMT #1](https://github.com/uibcdf/landscapemt/issues/1). Its intended
direction is not treated as an implemented or qualified public API. No source
changes or PR were made there. The Discussions catalog and its receiving are
tracked in [AlloMT #4](https://github.com/uibcdf/allomt/issues/4), with local
upkeep in [discussions.md](discussions.md).

During publication, a concurrent canonical-guide receipt was integrated without
altering its bytes. Independent central readback also corrected the old pending
registration status: AlloMT admission exists at
`adaef199b74c6da72ca43c21401c245990c70727`. [ADMISSION.md](ADMISSION.md) retains
the original source provenance and separates current-policy/member receiving
still owned by AlloMT #1. This administrative correction does not select
scientific methods or change the agreed objectives.

The software architecture, module layout, API, concrete backends, scientific
benchmarks and delivery order remain open. I01–I06 do not become accepted software
architecture through goal acceptance; I07's comparison objective is accepted
through P07, while its implementation remains to negotiate.

## R04 — Tool catalogue and exploratory comparison, 2026-11-23

Diego proposed mapping available tools to the negotiated needs, using observed
results to decide implementation order. He suggested PDB 1TCD, evaluated as a
dimer or monomer, as an initial system for comparing the tools and checking
which scientific questions their results can answer.

The [first-increment record](archive/first_scientific_workflow.md#1tcd-tool-pilot)
holds the pilot crosswalk and observations. The pilot uses biological assembly
A+B and the extracted chains as sensitivity controls. The candidate tools,
comparison criteria and implementation priorities remain under discussion.

Diego asked to document the full 1TCD study before extending work with elastic
networks. The [study plan](research/1tcd_study_plan.md) records the scientific
questions, inputs and comparisons for structural, mechanical, computational
and experimental approaches. It carries forward the pilot observations and
proposes a sequence based on the evidence available for each approach.

## R05 — ElastNetMT handoff and AlloMT pause, 2026-11-24

Diego confirmed that ElastNetMT owns development and delivery of the reusable
elastic-network methods reviewed for the pilot. The provider request is filed
from TopoMT, which supplies pocket memberships and descriptors for mechanical
analysis. AlloMT will use the resulting measurements to investigate allosteric
mechanisms. [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)

**G08.** AlloMT development and the 1TCD allostery study are paused until
ElastNetMT delivers the requested operations through its public interfaces and
reports their availability on the issue. The request includes a worked assembly
comparison to support resuming the [1TCD study](research/1tcd_study_plan.md).

## R06 — Provider delivery and 1TCD restart plan, 2026-11-29

Diego reopened the discussion and requested a review of the provider handoff
and a plan for continuing the study. ElastNetMT reported public source
operations and a reproducible 1TCD example on the same dimer pocket set.
The handoff commit is in ElastNetMT `main`. The receiving review reopened
the saved responses and scoring archives with the public readers.
[Provider response](https://git.uibcdf.org/MolI/elastnetmt/issues/10#issuecomment-12519) ·
[Receiving evidence](research/1tcd_study_plan.md#evidence-received)

**G09.** 1TCD study planning resumes after the provider delivery. The first
workflow record is active for design under AlloMT #2.
[First workflow record](archive/first_scientific_workflow.md)

The proposed next comparison uses 1TCD as the apo input and the experimentally
located BTS site in 1SUX as the independent localization reference. Compare the
native detector ranking and the elastic scores on the same pockets, then assess
mechanical responses at mapped catalytic regions. Choose the first implementation
contract after evaluating these results. [Restart plan](research/1tcd_study_plan.md#resuming-the-study)

## R07 — Tools for pharmacophore-guided allosteric design, 2026-11-29

Diego clarified that the current work is to equip AlloMT with tools for
allostery studies in the design of molecules with pharmacophoric potential.
**G10.** The development deliverable is reusable software. 1TCD supplies a
reference system for examples and validation. This changes the priority set in
R06, which proposed beginning with a target-specific ranking and response study.
[First development increment](archive/first_scientific_workflow.md)

The proposed first tool traces a candidate site's mechanical relationship to a
caller-specified functional region and retains its prepared receptor selection
for pharmacophore construction. Tests use positive and unsupported inputs to
verify maps and caller-visible outcomes. The initial provider probe checked
mechanical evidence on a saved 1TCD case and feature generation on a prepared
analytic control. [Provider boundary checks](archive/first_scientific_workflow.md#provider-boundary-checks)

## R08 — Allosteric comparisons and provider ownership, 2026-11-30

Diego reaffirmed that AlloMT develops tools for allostery and that BindingMT
and PharmacophoreMT retain their respective scientific operations. This
confirms the existing [allocation](COMPONENT_RESPONSIBILITIES.md) for binding,
pharmacophore modeling and screening. AlloMT supplies the allosteric question
and interprets evidence from the providers.

The implementation increment compares responses to perturbing a matched site
in two receptor states. It uses the same functional region to test whether the
modeled response changes across those states.
[State comparison contract](archive/first_scientific_workflow.md#comparing-allosteric-response-across-receptor-states)

## R09 — Resume with an application pilot, 2026-12-05

Diego asked to finish work in progress, publish the checkpoint on Forgejo
`main` and document what the library does and which cases have been executed.
After the pause, apply the implemented workflows to at least one concrete
problem. The application and its results will inform adjustments, missing
capabilities and which work to commission next.

The pilot system, question, evidence and decision criteria remain open. Choose
them together when work resumes. The existing case catalogue provides
reference inputs and recipes, and the accepted scientific scope remains broad.
[December 5 checkpoint](https://git.uibcdf.org/MolI/allomt/src/commit/474b39fa7881d54bdcf1b893df214565247c3edc/devguide/CHECKPOINT.md) · [Sample cases](COOKBOOK.md) ·
[AlloMT #3](https://git.uibcdf.org/MolI/allomt/issues/3)

## R10 — Exploratory Aurora A comparison, 2026-12-12

After the audit fixes, Diego requested continuation. The assistant chose
Aurora A as a provisional application because the repository already has
a reproducible population comparison and the same reporter has a fourth
published condition that can be excluded from the forecast. The choice
and decision criteria are working assumptions. The researcher's preferred
system and acceptable prediction error remain open.

The [pilot](aurora_a_tpx2_pilot.md) tests a specific Q02 distinction.
The fitted active-loop population increases in both preparations, while
the difference between those shifts remains unresolved. Keep the fitted
fraction distinct from catalytic function. No new scientific objective,
provider assignment or public interface was agreed.
[AlloMT #30](https://git.uibcdf.org/MolI/allomt/issues/30)

## R11 — Two Aurora A forecasts, 2026-12-12

Diego asked to continue. The assistant chose two published comparisons and
fixed numerical predictions and exploratory limits before reading the two
reserved values. The [results](aurora_a_transfer_validation.md) separate
improvement over a baseline from accuracy adequate for a decision. Both
comparisons improved on the baseline and exceeded the point error limits.
Keep the shift as a comparator for Q02. The acceptable error for a real
decision and the need for matched activity data remain open. No change to
the agreed objectives, provider roles or public interface follows.
[AlloMT #31](https://git.uibcdf.org/MolI/allomt/issues/31)

## R12 — Catalytic response scales, 2026-12-12

Diego asked to proceed with competing hypotheses and the search for
paired activity evidence. The assistant selected two published rate
comparisons, a 1.5-fold limit and a retrospective check on population
odds. The [results](aurora_a_response_scales.md) support recording the
quantity, baseline and scale together for Q02. A separate calculation
after scoring found much closer TPX2 factors for apparent efficiency
than for turnover in one study. The assays do not isolate a molecular
cause. The intended decision, its acceptable error and a matched series
remain open. The examples leave the public API and provider roles intact.
[AlloMT #32](https://git.uibcdf.org/MolI/allomt/issues/32)

## R13 — Comparing probe responses across scales, 2026-12-14

Diego authorized a reusable comparison of effects, uncertainty and
compatibility. The assistant chose matched pairs of probe observations
and separate assessments for context and prediction error. The
[operation](response_scales.md) supports additive changes, factors and
fraction odds. The caller declares which endpoint and tolerance apply.
The Aurora A application still uses its original point ranking. Q02
remains open for the scientific choice of reference and acceptable error.
The existing provider responsibilities remain unchanged.
[AlloMT #33](https://git.uibcdf.org/MolI/allomt/issues/33)

## R14 — Effects across assay backgrounds, 2026-12-14

After Diego asked to continue, the assistant chose seven [published
comparisons](response_transfer_panel.md) across M4, mGluR2 and PKM2.
Five transferred point predictions across four cases improved on
their control and met the exploratory limits. Each either crossed the
limit under the stated sensitivity analysis or lost its odds interval.
Q02 remains open on the required gain over a reference and the paired
evidence needed to establish it. This application adds no new API,
provider role or agreed threshold.
[AlloMT #34](https://git.uibcdf.org/MolI/allomt/issues/34)

## R15 — Method breadth and computing cost, 2026-12-27

The researcher questioned the focus on particular systems and the
expectation that the first few methods should fit those systems. They
agreed to broaden the review and raised the opportunity to develop
LandscapeMT through practical use. They asked for a resource assessment
and suggested small systems and implicit solvent as possible choices.

The [audit](METHOD_AUDIT.md) and [CPU timings](simulation_budget.md)
motivate the assistant's proposal to pause further footprint refinements,
start with five synthetic contrasts and test equilibrium redistribution
first. The model, benchmark values, spending limits and solvent choice
are working proposals. N04, N05, N07, N08 and N11 keep their original
scope. Q05, Q06, Q10 and Q11 remain open for molecular validation.
[AlloMT #54](https://git.uibcdf.org/MolI/allomt/issues/54)

## R16 — Predictive evidence and discriminating experiments, 2026-12-31

The researcher commissioned the ten next milestones proposed after #92.
The [#93 increment](predictive_planning.md) addresses N01/N03 with reusable
curated evidence, N05/P08 with experiment choice between explicit hypotheses,
and N02/N04/N13 with controlled predictive comparisons. This authorizes the
bounded work; it does not adopt one universal allostery model or establish
that a method is predictive simply because its implementation executes.

The assistant selected GRB2 and the expanded LacI dates, froze criteria and
recorded two input-calibration corrections before aggregate evaluation.
These system choices, abundance tolerance, prior probabilities and example
cost units are study decisions, not general researcher requirements.
Q03/Q04/Q05/Q06/Q11 remain open for broader coverage, causality, empirical
likelihood calibration and independent validation. Provider ownership and
the full N01–N13/P01–P10 scope remain intact.

## R17 — Sequential inference and validation, 2026-12-31

The researcher commissioned the next ten milestones and implementation without
unnecessary pauses. The [#94 increment](sequential_validation.md) advances observed
hypothesis updating, finite-scenario decision robustness, paired functional
prediction gain, observed mutation cycles, lineage sensitivity, CARDS eligibility,
population-only linkage and assembly bounds. It also measures a bounded PFK
attempt and supplies a concrete LandscapeMT receiving proposal.

These are assistant-selected scientific increments within N01/N02/N04/N05/N07/N13
and P07/P08. GRB2, LacI, HCN4, thresholds and calibration assumptions are study
choices, not new universal requirements. HCN4 became executable when its original
supplement was received; the reproduction is retrospective because published
outcomes were already known. It tests an explicit model limitation, without
promoting the model to a universal explanation. Q04/Q05/Q06/Q09/Q11 remain open
for causal evidence, empirical calibration, matched measurements and provider
receiving. Eight implementation themes have executed controls; PFK's paired
mechanical result and actual LandscapeMT execution remain pending.

## R18 — NMR and model discrimination, 2026-12-31

The researcher again requests the next ten milestones and implementation without
unnecessary pauses. The assistant selects [#95's increments](nmr_model_discrimination.md):
CHESPA, CHESCA residue correlations, observed HCN4 state diagnosis, paired-cycle
uncertainty, two-stage experiments, probabilistic forecast scoring, shared assembly
calibration, PFK timing, LandscapeMT receiving and catalogue repair.

Seven scientific operations have analytical controls. HCN4 reproduces published
state-specific point values under the original calibration; it remains retrospective.
LacI lacks complete same-date four-construct blocks under the frozen metadata rule.
CHESCA functional assignment and SVD remain explicitly unimplemented. A PFK journal
identifies pocket detection as the dominant completed stage, preventing unsupported
attribution of earlier timeouts to ENM solvers. TopoMT #206 owns further profiling.
LandscapeMT still fails its source import before equilibrium analysis.

The implementation order is an assistant interpretation of the commissioned
request. No new universal model, threshold or endpoint is agreed. Q04/Q05/Q06/Q09/Q11
remain open for empirical likelihoods, independent calibration, eligible replicated
observations, causal interpretation and actual provider receiving. Catalogues now
include R17/R18 cases as well as their limits.

## R19 — NMR interpretation and dependent evidence, 2026-12-31

The researcher again requests the next ten milestones and implementation without
unnecessary pauses. The assistant selects [#96's increment](nmr_functional_validation.md)
from R18's NMR/uncertainty/planning gaps and earlier mutation/route questions.
Seven public operations and five runnable cases now execute with original-method
Ackredit credit. PKA's protocol was recorded before numerical table inspection;
known published outcomes make this retrospective. Assignment discrepancies were
preserved, preventing an unsupported residue-level construct comparison.

HCN4's finite shared-calibration grid retains the transition-only model shortfall.
GRB2 shows why point sign reversals and enclosing-bound classifications differ;
DHFR shows strong contact-cutoff sensitivity in some paired masks. These findings
motivate empirical controls rather than new universal thresholds or mechanisms.
The GRB2 cycle examples also lose incorrectly inherited Spearman/SciPy credits.
The researcher has commissioned implementation, not adopted every chosen example
or interpretation as a scientific agreement. Q04/Q05/Q06/Q09/Q11 and provider
receiving remain open. No provider tree edits or new dynamics were needed.

## R20 — Cluster sensitivity and empirical forecasts, 2027-01-01

The researcher commissions the next ten milestones and asks for continuous
implementation where possible. The [R20 cases](evidence_calibration.md) follow
up on R19 and extend across structure, NMR, response forecasting and assembly.
The assistant selected complete-linkage cuts, a provisional PKA correspondence
rule, the LacI category margin and baselines, and the unit contact cost control.
The measured LacI panel contains one category and the assembly control uses
declared synthetic observations. These limits remain part of Q05/Q06/Q09/Q11.
Provider receiving was refreshed under the existing issues.

## R21 — Paired experimental evidence and shared calibration, 2027-01-01

The researcher commissions ten more milestones with implementation where
possible. [R21](paired_evidence.md) extends the R20 comparisons using
two nuclear channels, three paired dose readouts and simultaneous assembly
constraints. The assistant selected the narrower PKA and LacI test protocols
and the two-state control. The second LacI dose worsens loss on the dated panel
and the two nuclear partitions rarely agree on the same residue pairs.
These outcomes leave model selection and functional interpretation open.
Provider status was refreshed under the existing issues.

## R22 — Second-readout value and bounded activity, 2027-01-01

The researcher commissions another ten milestones with continuous work.
[R22](measurement_value.md) uses a declared conditional information gate,
paired loss comparisons and a separate LacI construct/date panel. The
assistant chose the fixed dependence and correlation grids and added the
best-single diagnostic after inspecting changed first choices. The two
LacI panels yield different conclusions about the value of a second readout.
Assembly controls now receive absolute measurements and intervals on fractions.
Provider gates and the need for independent molecular evidence remain open.

## Continuing the discussion

For each later round, record its date, the researcher's new or corrected
statements, interpretations/proposals, confirmed agreements and unresolved
questions. Update the current needs and design documents in the same increment.
Retain IDs and explain significant changes, including replaced or withdrawn
proposals. Ordinary document correction is allowed; meaningful decision history
and archived issue records retain their respective lifecycle rules.
