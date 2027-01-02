# Architecture discussion notes

These provisional interpretations support future design discussions. The
[Aurora A pilot](aurora_a_tpx2_pilot.md) composes population shifts and
a four-condition contrast within one example. The [follow-up](aurora_a_transfer_validation.md)
keeps the three forecasting inputs separate from the fourth observation.
The [rate comparison](aurora_a_response_scales.md) separates the
registered scores from the later explanation using ATP Km. The
[response scale operation](response_scales.md) now owns comparison
of supplied probe responses and error ranges. The example retains
the study-specific ranking, point decisions and ATP analysis.
The [seven-case replay](response_transfer_panel.md) calls the same
operation twice so a boundary in a sensitivity range preserves the
separate point estimate.
[AlloMT #3](https://git.uibcdf.org/MolI/allomt/issues/3)

Read [the researcher's needs](RESEARCHER_NEEDS.md),
[accepted objectives](OBJECTIVES.md) and [the discussion record](DESIGN_DISCUSSION.md)
first. R03 accepts scientific breadth and provider coordination; the software
architecture remains provisional. No source-module tree,
domain class hierarchy, public API, backend or scientific result schema is
selected by this document. The first public operation assesses mapped candidate
sites from an ElastNetMT response. [Implementation contract](archive/first_scientific_workflow.md#using-the-site-assessment)

## R17 sequential scientific interpretation

The subsequent [R18 increment](nmr_model_discrimination.md) adds seven independent
standard-library operations. NMR records preserve assignments and a common panel;
two-stage planning reuses the existing plan plus explicit pair likelihoods;
forecast scoring reuses observed outcomes. State diagnosis consumes an existing
prediction and separately supplied fourth-ligand evidence. Assembly contrasts
reuse fraction-bound results with one shared calibration. No general solver,
state-estimation service or new mandatory dependency is introduced.

The [R17 operations](sequential_validation.md) retain exact hypothesis, assay,
residue, state and normalization identities. Observed updates reuse declared
likelihoods; finite-scenario comparison reuses evaluated plans. CARDS eligibility
consumes existing labels. Population linkage uses supplied state fractions and
does not infer states, kinetics or equilibrium. Two-ligand binding and chemical
substituent cycles have separate public contracts despite a shared algebraic sum.
Assembly bounds preserve missing activities and feasible normalized fractions.
The new core modules use the standalone standard-library profile and the existing
optional Ackredit integration; no provider dependency or backend is newly adopted.

## R16 evidence and experiment choice

The [R16 increment](predictive_planning.md) adds dependency-free domain
operations for allostery evidence and finite-hypothesis measurement choice.
Acquisition remains with Sabueso; caller-supplied likelihoods do not create
a general state/kinetic inference engine in AlloMT. Existing provider
operations supply the structural and sequence-case inputs.

## R15 method comparison

Keep a forecast's inputs separate from the measurements that test it.
A common set of [diagnostic controls](METHOD_AUDIT.md#five-controls)
can exercise different observables without imposing a universal
representation. Preserve explicit state identity, conditioning and
sampling evidence through provider handoffs. Keep exact arithmetic
checks runnable without a simulation engine.

## Product journey to explore

The needs suggest several useful entry points: discovering candidate sites,
investigating a known site/mechanism, retrieving reported ligands, analyzing
existing simulations, planning experiments, and designing interventions. The
following is one illustrative journey, not a compulsory pipeline or runtime graph.

```mermaid
flowchart LR
    T["Target and scientific question"] --> K["Relevant reported knowledge"]
    T --> A["Allosteric analyses"]
    K --> A
    A --> H["Candidate sites and mechanistic hypotheses"]
    H --> D["Ligand, peptide, mutation or assembly design"]
    H --> S["Simulation proposals and analysis"]
    S --> A
```

Whether and how these activities share contracts, data and reusable operations
is part of the negotiation. An entry point should not be assumed to require an
online query or a complete campaign merely because that is shown in one journey.

## Design dimensions raised by the needs

| Dimension to investigate | Needs motivating it | Open questions |
| --- | --- | --- |
| Target, assembly, conformations and functional reference | N01, N08, N10, N12 | Q01, Q02 |
| Reported knowledge and experimental context | N01, N03 | Q03 |
| Candidate sites, perturbations and signed functional predictions | N01, N04, N08, N13 | Q02, Q05, Q09 |
| Mechanisms, communication paths and resolution | N02, N05 | Q04, Q06 |
| Experiment proposals and existing-trajectory analysis | N05, N08, N12 | Q06 |
| Third-party/native methods and ML/AI | N04, N06, N07 | Q05, Q07 |
| Molecular/peptide design, selectivity and assembly modulation | N09, N10, N11, N12 | Q08, Q09 |
| Composable scientific operations and workflow entry points | N01–N13 | Q01, Q08, Q10 |

These are discussion dimensions, not proposed Python package names. Their
boundaries and granularity should follow the negotiated needs and concrete cases.

## Existing ecosystem constraints

The [ecosystem map](ECOSYSTEM.md) and canonical MolSysSuite guide retain their
authority for provider ownership. Molecular representation and shared structural
operations belong to MolSysMT; TopoMT owns cryptic-pocket detection, BindingMT
binding-energy calculation/prediction, and ElastNetMT reusable ENM calculations.
General landscape/state/kinetic work is coordinated with LandscapeMT.
Pharmacophore, peptide and visualization capabilities retain their owners.
The detailed [responsibility map](COMPONENT_RESPONSIBILITIES.md) distinguishes
provider work from AlloMT's allostery-specific methods and interpretation.
Sabueso supplies scientific knowledge through its
own contracts. Requested integrations do not establish that every required API
is already implemented or that new runtime dependencies have been selected.

AlloMT's methods and workflows should remain usable through its own scientific
interfaces, while MolI/Praxis/agent hosts can compose them under their contracts.
Cross-component requirements are reported to their owners through linked issues.
No new cross-component contract is imposed by these notes.

## Proposals and decisions

The initial interpretations I01–I05 are recorded in
[R01](DESIGN_DISCUSSION.md#r01--researcher-vision-and-discussion-process-2026-11-15).
None is yet an agreed software architecture. Subsequent rounds will identify which
concepts, operations and result meanings are necessary, refine this document,
and record the rationale for accepted, revised or withdrawn proposals.

## R02 implications to negotiate

[The coverage audit](DESIGN_AUDIT.md), [method review](METHODS_AND_TOOLS.md)
and [recent research](RESEARCH_LANDSCAPE.md) motivate further questions:

- How to keep pocket geometry/ligandability, functional coupling and an
  intervention's response profile distinct while composing them in workflows.
- How to retain method-specific input/output resolution, normalization,
  reference conditions and uncertainty rather than treating every score as one
  generic allostery probability.
- How to distinguish reported knowledge, measured/simulated inputs, independent
  generated conformers, biased trajectories and learned propagation endpoints.
- How named optional methods carry source/model/asset rights and actual route
  qualification; a root permissive license alone does not establish the full route.
- How mutation, linker, conformation and assembly design use provider operations
  while AlloMT contributes the declared allosteric objective and its evaluation.
- How comparisons/benchmarks could support the requested native scientific
  development and distinguish accuracy, uncertainty, generalization and cost.

The earlier conceptual views of public operations, method implementations and
traceable results are explicit as I06 and remain provisional architectural views.
Contrast against computational and experimental references is explicit as
I07/P07; its scientific objective is accepted in R03. All P01–P10 are now
accepted goals in [the extension register](PROPOSED_EXTENSIONS.md), without
creating Python packages, public classes, dependencies or cross-component contracts.

## R03 constraints on subsequent design

Keep several independently useful scientific approaches and entry points possible.
No universal pocket-to-ligand pipeline, thermodynamic cycle, perturbation model,
state model or path representation is selected. Method-specific contracts can
differ while preserving the quantities, molecular correspondence and evidence
needed at their actual boundaries.

Native allostery-specific algorithms are a substantial AlloMT responsibility.
Reusable pocket, binding, ENM and landscape capabilities keep their scientific
owners, whether supplied by native or third-party methods. Missing provider
operations require coordination, not a duplicate engine here. Provider scope or
an illustrative API does not establish a working integration.

The [resource catalog](discussions.md) supports open exploration and comparison;
it is not an extension/plugin registry or a list of runtime dependencies. A
bounded implementation issue defines that increment's evidence and interfaces
without limiting the wider scientific objectives.

## R19 received composition

The [R19 implementation](nmr_functional_validation.md) preserves independently
usable records for NMR matrices, paired shift experiments, mutation backgrounds,
conditional observations, forecast groups and graph masks. It composes existing
results and explicitly supplied optional numerical/graph providers. Source
identities, missing coverage, reference conditions and executed credit remain
attached. This is a received implementation choice for #96, not agreement on
one universal model or a new mandatory core dependency.

## R20 received contracts

The [R20 cases](evidence_calibration.md) keep a CHESCA analysis and its
complete-linkage cut available to condition-deletion comparisons. Empirical
forecast records retain calibration IDs, category order and declared transfer
assumptions through scoring. Assembly compatibility composes the existing
shared-activity bound and observed functional contrast records. These operations
use the standard-library core and the optional application credit session.

## R21 paired evidence contracts

[R21](paired_evidence.md) retains the measurement axes and original block IDs
alongside the fitted pair tables. The results compose with the existing adaptive
planner and categorical scorer. Nuclear clustering compares channel-specific
eligibility on a common source panel. The two-state assembly receiver composes
previously checked contrasts with a common exact reference.

## R22 value and feasibility contracts

[R21](paired_evidence.md) supplied calibration tables for the first dependent
readout cases. [R22's follow-up operations](measurement_value.md) preserve
single-readout marginals across dependence scenarios and report paired losses
on declared independent blocks. The bounded absolute assembly receiver retains
matched observations and separate activity-order regions.
