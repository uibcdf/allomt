# Initial roadmap

Start with reusable site evaluation for pharmacophore-guided allosteric
design. Use the ElastNetMT handoff and small prepared controls to exercise
the first molecular correspondence and interpretation contracts.
[First development increment](pending_proposals/first_scientific_workflow.md) ·
[1TCD reference protocol](research/1tcd_study_plan.md)

N01–N13 and P01–P10 describe the agreed scientific scope, which remains open to
further objectives. Architecture and delivery priorities await future discussion.

## W0: component foundation

Owner: [AlloMT #1](https://github.com/uibcdf/allomt/issues/1).
Central admission: [MolSysSuite #202](https://github.com/uibcdf/molsyssuite/issues/202).
The initial PR #203 was withdrawn when Diego selected an issue-first contribution
route in other UIBCDF repositories. Central admission was published in
`adaef199b74c6da72ca43c21401c245990c70727`. The official post-admission generator
ran successfully and the generated `policy-v1.6.0` caller was integrated. The
admission record tracks the remaining qualification and receiving work.
[Admission status](ADMISSION.md)

Establish the official Python scaffold, MIT license, local contributor routes,
issue-backed report queues and archive, canonical guide relationships and
explicit scientific scope. Qualify local import/build/reporting/quality and
repository checks. Record hosted compatibility, branch protection, developer
workspace receiving and coverage applicability with their actual evidence.
The source foundation alone has no scientific or public-release qualification.

## W1: researcher needs and negotiated design

Current owner: [AlloMT #3](https://github.com/uibcdf/allomt/issues/3).

Maintain [the needs](RESEARCHER_NEEDS.md), [discussion history](DESIGN_DISCUSSION.md),
[questions](DESIGN_QUESTIONS.md) and [provisional architecture](ARCHITECTURE.md)
over the planned discussion rounds. Faithfully capture the broad scientific
vision, clarify concrete contexts and distinguish proposals from agreements.

R02 supplies a [coverage audit](DESIGN_AUDIT.md),
[established methods/tools](METHODS_AND_TOOLS.md),
[recent research](RESEARCH_LANDSCAPE.md) and
[extensions](PROPOSED_EXTENSIONS.md). R03 accepts all ten extensions and the
surveyed traditional method families. Keep exploring further goals and conceptual
routes; do not use a first workflow or framework to bound the product.

Maintain [accepted objectives](OBJECTIVES.md) and
[component responsibilities](COMPONENT_RESPONSIBILITIES.md) as the discussion
continues. Coordinate TopoMT pockets, BindingMT binding energetics, ElastNetMT
ENM work and LandscapeMT landscape/state/kinetic work. Provider API contracts,
backend adoption and scientific evidence remain separate from goal acceptance.

The [Discussions resource catalog](discussions.md), owned by
[AlloMT #4](https://github.com/uibcdf/allomt/issues/4), supports this exploration
with source/version, ownership, rights and evidence-aware resource threads.

## W2: tools for pharmacophore-guided allosteric design

Assess candidate site-to-functional-region response on a declared receptor
context. Preserve the prepared receptor selection for PharmacophoreMT and
verify the public provider calls, saved evidence and invalid or unsupported
inputs. Keep backend acquisition, attribution and installed receiving scoped
to the actual operation. Use verification cases with documented identities
and compare their results against the operation's contract.
[AlloMT #2](https://git.uibcdf.org/MolI/allomt/issues/2) ·
[First result contract](pending_proposals/first_scientific_workflow.md#first-result-contract)

Build on the mapped site to support complementary pharmacophore hypotheses,
candidate molecule evaluation, and selectivity across relevant receptor states.
Use PharmacophoreMT and BindingMT for their modeling and screening operations.
AlloMT owns the criteria and evidence for allosteric action.

### Implementation milestones

Organize implementation around a complete scientific question with prepared
inputs, a reusable entry point, a runnable example and informative controls.
Individual operations remain available for other compositions.

1. **Compare candidate sites.** Evaluate the same pockets against one declared
   functional region and matched control regions. Show both the PRS ranking
   and the evidence for preferential response across settings. Carry a chosen
   site through a paired model comparison and retain its receptor selection
   for PharmacophoreMT. [Implemented comparison and replay](pending_proposals/first_scientific_workflow.md#comparing-candidate-sites-against-control-regions)
2. **Explain candidate communication mechanisms.** Use mapped contact or
   interaction evidence and mechanical response to propose alternative residue
   routes between the site and functional region. Compare their agreement
   across compatible models or structures. Report the evidence along each
   route and design a perturbation that can discriminate between alternatives.
   The first implementation uses contact-supported correlations and tests
   exclusive interior residues by masking their graph nodes. The checks include
   an analytic branched control and a mapped 1TCD case.
   [Implemented route comparison](pending_proposals/first_scientific_workflow.md#comparing-communication-routes-and-perturbations) ·
   [Mechanism questions](DESIGN_QUESTIONS.md#q04--mechanisms-paths-and-resolution)
3. **Evaluate predictions for design.** Collect independent references with
   documented positive and negative or unresolved cases. Benchmark candidate
   recovery and coverage against geometric and mechanical baselines. Relate
   selected mechanisms to matched functional evidence and test which
   conclusions depend on the probe or state. Hand off the design selections
   and consume provider results at their declared endpoints.
   [Validation objective](PROPOSED_EXTENSIONS.md#p07--calibrated-comparisons-and-a-scientific-validation-workbench)

### Proposed MVP acceptance milestone

The source workflow and first structural panel are implemented. The recorded
results define which recovery and communication outcomes were observed.
[MVP replay and evidence](pending_proposals/first_scientific_workflow.md#mvp-workflow-and-structural-evaluation)

The first diagnostic extension applies disjoint functional selections and
matched pocket controls to the same fixed candidates. Its output preserves
the original scores, maps, coverage and independent reference locations.
Generalization of this new ranking requires a separate panel.
[Matched-control evidence](pending_proposals/first_scientific_workflow.md#matched-pocket-controls-and-distal-selection)

Deliver the evaluation increment under AlloMT #2 as one usable workflow for
an allosteric design question. Starting with prepared receptors, declared
functional regions and pocket or provider inputs, run the candidate comparison,
model sensitivity analysis and communication hypotheses together. Return an
inspectable result with the original selections, configuration evidence and
coverage for each candidate. Carry the selected receptor atoms forward to
PharmacophoreMT. Binding and docking results come from BindingMT when needed.

Evaluate the same detected pockets using the native geometry score and the
available mechanical measures. Freeze the case inputs, reference mapping and
recovery criteria before inspecting rankings for independent cases. Report
localization overlap, reference coverage and rank at a declared cutoff in the
list. Distinguish a reference missed by pocket generation from a missed rank,
an unranked candidate with unavailable model evidence and an unresolved case.
Keep functional measurements with their probe, intervention, endpoint and
uncertainty when available.

Use 1TCD and the mapped 1SUX BTS interface as a development reference for
localization and assembly handling. Include cases from distinct protein
families with held-out structural references and exercise an analytic missing
or negative control. AlloBench is a candidate source for independently mapped
allosteric and active sites. This first panel checks repeatability, coverage and
failure behavior. Performance and functional claims follow the scope of the
available reference evidence. [1TCD reference protocol](research/1tcd_study_plan.md) ·
[AlloBench study](https://doi.org/10.1021/acsomega.5c01263)

Close this milestone when a documented command can reproduce the comparison
and inspectable results from versioned inputs in a clean environment. Record
the executed provider versions and report failures alongside successful cases.
Keep the individual operations available for other scientific workflows.

### MVP closure work plan

Close [AlloMT #2](https://git.uibcdf.org/MolI/allomt/issues/2) with a
reproducible design workflow that carries an assessed protein site into a
PharmacophoreMT hypothesis. The audit at `82d283a` reproduced the chemical
control and the incomplete-connectivity diagnostic on the deposited 1TCD
structure. The same audit passed 119 local tests and an isolated Python 3.14
wheel smoke test. The protein handoff is the first implementation priority.
[Prior provider evidence](pending_proposals/first_scientific_workflow.md#provider-boundary-checks)

1. **Freeze the replay inputs and controls.** Use 1TCD/1SUX and the mapped
   BTS contact reference in the existing design manifest. Record the receptor
   hashes, assembly, chain correspondence, frame and chemical state. Declare
   the reference site for the handoff control, the ranking criteria for
   candidate selection, and the intended PharmacophoreMT profile before the
   scored replay. Use the deposited 1TCD input for the incomplete-connectivity
   control and a recorded shortlist with no eligible sites for the empty
   outcome. Retain the current structural panels as regression baselines. The
   deliverable is a versioned manifest with the expected outcomes of all
   three controls.
   [Design manifest](validation/design_panel.json) ·
   [Existing shortlist criteria](pending_proposals/first_scientific_workflow.md#shortlists-for-state-selective-design)

2. **Prepare and verify the protein handoff.** Use a qualified MolSysMT
   preparation or a documented prepared receptor from its owner. Record the
   exact correspondence from the assessed structure to the prepared receptor,
   including assembly, chemical state and frame. Verify each selected atom
   before passing it to PharmacophoreMT. Report missing or ambiguous matches
   and preserve the provider's preparation diagnostics. Run feature capture
   and bounded hypothesis generation on the mapped reference site. The
   deliverable is one executed protein handoff with native hypotheses and
   traceable receptor atoms. Route any missing preparation or modeling
   capability to its provider with the minimal reproducer.
   [Component responsibilities](COMPONENT_RESPONSIBILITIES.md)

3. **Compose, replay and document the design workflow.** After the protein
   handoff passes, expose a documented invocation that runs from the installed
   AlloMT artifact with pinned provider inputs. Reuse the candidate comparison,
   state or model sensitivity, communication evidence and provider handoff.
   Record the selection source, original and prepared atom identities,
   controls, units, model coverage, rejected candidates, provider versions
   and hypothesis enumeration outcome. Run the valid reference, incomplete
   chemistry and empty-shortlist cases in a clean environment. Replay existing
   held-out cases against the frozen geometry and mechanical baselines and
   report detection misses, rank misses and unranked references. At the
   checkpoint, update the first-workflow report and its validation links with
   the exact installed artifact and executed commands.
   [Held-out structural evidence](pending_proposals/first_scientific_workflow.md#held-out-structural-recovery)

In parallel, recover hosted validation under
[AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1). The audited Forgejo
head had a waiting [CI run](https://git.uibcdf.org/MolI/allomt/actions/runs/67)
and a failed [policy run](https://git.uibcdf.org/MolI/allomt/actions/runs/68).
Confirm runner availability and the reusable policy workflow with the
infrastructure owners. Declare NetworkX in the applicable test environment,
verify that the graph tests execute, and add a smoke check that imports and
exercises the installed artifact outside the checkout. Record the exact-head
hosted evidence in the admission record.
[Member receiving](ADMISSION.md#remaining-member-receiving-route)

After this checkpoint, select an independent case with matched functional
measurements. Freeze the construct, probe, intervention, endpoint, conditions
and expected comparison before replay. Compare the measured effect with the
site and mechanism evidence using the existing functional readout tools. Add
mutation comparisons when matched variant observations are available.
[Functional evidence contract](pending_proposals/first_scientific_workflow.md#assessing-probe-dependent-functional-modulation)

## Later integration and delivery

Assess visualization, additional mechanisms/methods, portable results, scientific
benchmarks and distribution when actual workflows justify them. A first public
release needs its own reviewed version, package plan and installed-artifact
evidence. No package publication or additional scientific campaign is authorized
or claimed by this roadmap.
