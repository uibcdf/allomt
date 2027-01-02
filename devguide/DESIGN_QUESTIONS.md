# Open design questions

**Status:** updated through R18. P01–P10 and broad objective exploration are
accepted; their implementation details remain open. Q12 records that resolution
and the remaining coordination questions. Q01–Q10 originate in R01; Q11/Q12
were added in R02.
The [R18 cases](nmr_model_discrimination.md) add evidence for Q04/Q05/Q06/Q09/Q11
without closing their causal, calibration, paired-data or provider requirements.
Raw NMR receiving and CHESCA functional assignment/SVD remain explicit follow-ups.
They organize future conversations; they are not a questionnaire that must be
answered at once or a selected architecture. See [the needs](RESEARCHER_NEEDS.md)
and [the discussion history](DESIGN_DISCUSSION.md).

## Q01 — Target inputs and scientific context

Related needs: N01, N02, N03, N10, N12.

What may the researcher supply initially: a target identifier, sequence,
structure/model, prepared assembly, ensemble or existing trajectories? How are
relevant conformations, partners, biological assembly, conditions and known
functional regions established? Which cases need to work with incomplete knowledge?

## Q02 — Functional reference and modulation direction

Related needs: N01, N08, N10, N12, N13.

What does positive or negative modulation mean for each requested workflow:
catalytic activity, orthosteric binding, another functional response, stability,
state preference or molecular association? What is the reference intervention,
ligand/state and comparison? How should unknown/unsupported outcomes and
uncertainty be presented? How is orthosteric structural change measured alongside
functional change and broader stability? These are operation-specific questions;
they do not require every AlloMT function to use one universal response schema.

Should the outputs distinguish affinity, efficacy, pathway/partner bias and
kinetics, including intrinsic allosteric agonism where applicable? Which labels
describe a supported neutral result versus insufficient
evidence? How should site geometry and mechanical susceptibility be kept distinct
from intervention-specific pharmacology? See accepted objectives P01–P03.

The first implemented functional comparison uses four matched conditions at
fixed probe and intervention levels. It reports a contrast on the declared
endpoint scale with an explicit margin and uncertainty. A measured dose
profile applies that contrast at declared concentration pairs with shared
controls. Paired experiment analysis also resolves the conditional effect
of adding the intervention at a fixed probe when the corresponding arms
are matched. The four-arm net contrast retains its own coverage and bounds.
Endpoint and assay selection and predictive dose-response models remain open.
[Functional comparison contract](archive/first_scientific_workflow.md#assessing-probe-dependent-functional-modulation) ·
[Measured concentration profiles](archive/first_scientific_workflow.md#assessing-a-measured-concentration-series) ·
[Paired experiment effects](archive/first_scientific_workflow.md#assessing-paired-functional-effects-by-experiment)

As scientific motivation, a primary study of LY2033298 at muscarinic receptors
reported different modulation signs depending on the orthosteric probe and
measured pathway, and differences between affinity and signaling effects.
This motivates retaining context in the discussion; it is not an AlloMT method
or a prediction validated for other target classes.
[Valant et al., Molecular Pharmacology (2012)](https://pubmed.ncbi.nlm.nih.gov/21989256/).

The [R10 pilot](aurora_a_tpx2_pilot.md) and
[R11 follow-up](aurora_a_transfer_validation.md) leave two questions for future
comparisons. The two forecasts improved on baseline but exceeded the
exploratory limits. What prediction error would change the intended decision?
When should a shift in a state reporter require confirmation against a
matched activity measurement?

The [R12 rate comparison](aurora_a_response_scales.md) also asks which
quantity governs a decision. How should the researcher specify a change
in absolute rate, a fold response or an apparent catalytic efficiency?
The [R13 operation](response_scales.md) accepts absolute and fold limits.
Choosing a scientifically meaningful limit and justifying common
calibration remain study decisions. In the [R14 PKM2 example](response_transfer_panel.md),
the transferred factor meets the point limit and the target control
performs better. What improvement over the control would change the
decision, and what paired data would establish it?

## Q03 — Knowledge retrieval and reported modulators

Related needs: N01, N03, N11.

Which knowledge should AlloMT request from Sabueso, and which direct data-source
access, if any, should be maintained elsewhere or locally? How should reported
ligands, sites, evidence, conditions, target/sequence numbering and conflicting
claims be represented? What constitutes useful coverage of the reported ligand
set? What must work with supplied/offline knowledge?

How should predicted pocket/resource annotations remain separate from reported
experimental modulators, including negative or conflicting results? What source
coverage is actually known for each retrieval?

R16 implements exact curator-declared contexts and source receipts with
[explicit limits](predictive_planning.md#target-evidence). Synonym resolution,
automatic biochemical curation and completeness of literature coverage remain
open; a successful DOI lookup does not settle them.

## Q04 — Mechanisms, paths and resolution

Related needs: N02, N05, N08.

What should a characterized mechanism contain beyond a path visualization?
Should the product report individual paths, alternative routes, networks,
conformational transitions or combinations? What qualifies atomic detail, and
what should be returned from residue-level or coarse-grained inputs? What
evidence is needed for directional/causal interpretations and uncertainty?

How should path/network stability be assessed across replicas, alternative
estimators, resolutions and functional states? What intervention would help
discriminate a proposed communication mechanism from a correlation pattern?

An implemented structural comparison tests directional agreement at exact
atom matches for a specified perturbation. A contact-supported route comparison
also tests alternative residue sequences across compatible models and reports
the effects of masking a route-specific node. The choice of evidence estimator,
structural anchors, physical perturbation and validation endpoint remains open.
[Directional motion comparison](archive/first_scientific_workflow.md#comparing-a-site-perturbation-with-structural-motion) ·
[Communication route comparison](archive/first_scientific_workflow.md#comparing-communication-routes-and-perturbations)

The [Aurora A control](aurora_a_partner.md) shows why the reference
matters. Adding mobile TPX2 decreased the reporter fluctuation at fixed
geometry, while the full complex had a larger fluctuation than the
separate TPX2-free structure. Which measured reporter could distinguish
these contributions under matched conditions?

## Q05 — Accuracy, cost and rapid screening

Related needs: N01, N04, N07.

What makes a site prediction successful, and against which references? What
computational budgets, hardware, runtimes and input requirements are acceptable?
How should speed/accuracy tradeoffs, candidate rankings and escalation to more
expensive analyses be evaluated? No numerical method is selected by this question.

Would PRS/ESSA-like baselines be informative on the selected cases, and how should
their outputs be compared with site ML and more expensive physical analyses?
The [proposed use of the ElastNetMT handoff](METHODS_AND_TOOLS.md#proposed-use-of-the-elastnetmt-handoff)
maps delivered operations and additional evidence to each need and extension.

R15 identified [short CPU timings](simulation_budget.md) for Q05 and Q06.
What precision and sampling budget would justify new trajectories over
existing data? Which observable tolerates a solvent approximation?

## Q06 — Simulation experiments and their analysis

Related needs: N02, N05, N08, N10, N12.

What should an MD experiment proposal deliver: hypotheses, system preparation
requirements, controls/comparisons, sampling/replica plans, observables and
analysis/uncertainty criteria? Which information-theory questions matter first?
Who would execute simulations and how would that integrate with the ecosystem?
How should results distinguish functional changes, local structural changes and
global effects? The current request establishes planning and analysis needs;
simulation execution is a separate topic to negotiate.

What analysis is valid for biased versus unbiased trajectories, independent
generated conformers and learned time-lagged propagation? Which experiments
would most reduce uncertainty for a given budget, and which complementary
measurements would test the mechanism (P03, P06, P08, P10)?

## Q07 — Third-party methods, native research and ML

Related needs: N04, N06, N07.

Which initial methods/models fit the desired tasks and permissive licensing?
How should code, model weights, data and online-service permissions be assessed
for actual intended use? Are pretrained inference, model training and fine-tuning
all desired? What tasks, reference datasets, generalization tests, uncertainty
and cost comparisons would establish that our native algorithms improve on the
adopted baselines? How should native and third-party routes coexist or evolve?

How should mixed bundled notices, model/checkpoint terms and dataset/service
rights be evaluated against the requested permissive criterion? The reviewed
BioEmu2 notices illustrate why the core license alone is insufficient. No
external route is selected by the [tool screening](METHODS_AND_TOOLS.md).

## Q08 — Molecular design and conformational selectivity

Related needs: N09, N10, N11.

What should AlloMT contribute to ligand, pharmacophore, peptide and bifunctional
design, and what should the existing scientific components supply? What objects
and scientific requirements pass between them? For ortho-allo molecules, how
should simultaneous engagement, linker geometry and the desired effect be
evaluated? What defines the target and competing conformations for selectivity?

How should joint engagement, linker entropy/cooperativity, off-target selectivity
and modality-specific developability be balanced? Which of those quantities
can actually be evaluated by the available providers (P03, P05, P09, P10)?

R07 prioritizes the transfer of a mapped, prepared receptor site to
PharmacophoreMT. Which functional-region response and chemical-state evidence
should accompany a candidate site or molecule in the first design tool?
[First result contract](archive/first_scientific_workflow.md#first-result-contract)

The functional selection operation evaluates measured candidates against a
declared objective at exact doses on a common assay scale. Its M4 replay
links the decisions with each candidate's structural site. Context
objectives can require effects in distinct assays on their respective
scales. A quantitative modulation difference requires a common calibration
and matched intervention concentration. Evidence for conformational
selectivity remains a separate validation question.
[Functional selection](archive/first_scientific_workflow.md#selecting-candidates-against-a-functional-objective) ·
[Functional selectivity](archive/first_scientific_workflow.md#selecting-candidates-across-functional-contexts)

## Q09 — Assembly modulation and mutation design

Related needs: N08, N12, N13.

Does designing an allosteric region mean identifying a region for a modulator,
engineering the region through mutations, or both? Which association states and
measurements matter for protein complexes, multimers and DNA/RNA-containing
associations? Which mutations and contextual comparisons should be considered,
and what would count as strengthening or weakening the known mechanism?

Does improving a mechanism mean changing its magnitude, desired activity,
specificity or another endpoint? Are epistasis, suppressor/rescue mutations and
resistance forecasts useful extensions, with folding/stability controls (P04)?

## Q10 — Illustrative cases and later implementation priorities

Related needs: N01–N13.

Which diverse examples expose additional needs, alternative conceptual approaches
and useful outputs? They support continued broad exploration; choosing one is
not required to define objectives. No example closes the scope.

When implementation is commissioned, which bounded case should become an increment
under [AlloMT #2](https://github.com/uibcdf/allomt/issues/2), with its own success
criteria? That later delivery choice does not select the whole product's scope.
Need ordering and catalog order do not imply delivery priorities.

R04 starts with a tool-to-need crosswalk and a proposed 1TCD comparison. Which
outputs would support each intended use, and which need could become the first
bounded implementation after observing the pilot? The
[1TCD study plan](research/1tcd_study_plan.md) defines candidate comparisons
across methods and their data requirements.

R06 recorded the provider handoff and a 1TCD comparison protocol. R07 uses
this material to validate reusable tools for site assessment and pharmacophore
handoff. [First development increment](archive/first_scientific_workflow.md)

For Q10 and Q11, [R15](METHOD_AUDIT.md) proposes analytical contrasts
before more system-specific refinements. Which independent measurements
can test both a population shift and binding linkage with fixed states?

## Q11 — Evidence, uncertainty and native-method evaluation

Related needs: N01, N02, N04, N06, N07; accepted objective P07.

Which reference measurements and negative/neutral cases define success for each
task? How should target/family, ligand-scaffold and temporal separation limit
training/test overlap? What calibration, robustness, out-of-domain and cost
criteria should support comparisons and the goal of improving native methods?
How should unresolved, failed and contradictory results be presented?

[R17](sequential_validation.md) now preserves unsupported mechanism observations,
scenario sensitivity, conditional block uncertainty, missing assay arms and
unvisited/constant regimes explicitly. HCN4 provides an observed counterexample
to a restricted population model. These controls do not settle cross-family
predictivity, full phylogenetic correction, causal pathways or general model choice.

R19 extends Q04/Q05/Q06/Q09/Q11 with [executed cases](nmr_functional_validation.md):
how should conflicting published NMR assignments be resolved before cross-construct
interpretation; which independent functional labels and replicate experiments
support shift-based hypotheses; and which prospective observations distinguish
mutation-response sign changes from cutoff-sensitive graph masks? Conditional
updates and exact forecast partitions now execute, while their empirical
likelihoods and population calibration remain open questions.

## Q12 — Accepted extensions and remaining coordination

[R22](measurement_value.md) informs Q05/Q06/Q09/Q11. Are date-level gains
reproducible on a larger independent assay, and can matched absolute activity
and assembly measurements locate a joint calibration region? The cutoff replay
also constrains which nuclear cluster pairs are useful for follow-up.

[R21](paired_evidence.md) informs Q05/Q06/Q09/Q11. Future decisions should
identify which measurement pairs improve held-out observational predictions
and which jointly constrain the same assembly model. Separate-nucleus
concordance motivates matched independent functional evidence.

[R20](evidence_calibration.md) adds evidence for Q05/Q06/Q09/Q11. It raises
which controls span the full response category set, how to qualify assignment
and sampling concordance across conditions, and what independent observations
can distinguish route-mask and redistribution models from their baselines.

Related needs: N01–N13; accepted objectives P01–P10.

**Resolved in R03:** all ten extensions are accepted. Continue expanding goals;
do not restrict them to one framework or application. The historical
[proposal register](PROPOSED_EXTENSIONS.md) now records this accepted status.

**Open:** which operation-specific contracts, provider contributions and evidence
will support each integration? Follow the
[responsibility map](COMPONENT_RESPONSIBILITIES.md), including TopoMT, BindingMT,
ElastNetMT and LandscapeMT. Which further goals or approaches emerge from later
rounds and the [Discussions catalog](discussions.md)? Acceptance does not select
packages, models, a benchmark or a delivery sequence.
