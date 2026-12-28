---
summary: Maintain researcher needs and the negotiated AlloMT design across discussion rounds.
issue: uibcdf/allomt#3
status: active
opened: 2026-11-15
closed:
verification: inspected
area: [scientific-design, requirements]
guard:
normative:
blocked_by: []
supersedes: []
---

# Researcher needs and iterative design

## What

Maintain the scientific/product needs and the evolving AlloMT design throughout
several discussion rounds. The current phase is understanding the researcher's
needs; it does not finalize architecture, methods or implementation priorities.

## How

Use [the need inventory](../RESEARCHER_NEEDS.md),
[discussion history](../DESIGN_DISCUSSION.md),
[open questions](../DESIGN_QUESTIONS.md) and
[architecture notes](../ARCHITECTURE.md) as the maintained design surface.
Distinguish researcher statements, assistant interpretations, proposals, confirmed
agreements and unresolved questions. Retain stable IDs and reasons for significant
changes; reconcile each new round into the current documents and its history.

## Why

The researcher supplied thirteen needs spanning knowledge, prediction,
mechanisms, experiments, native/third-party methods, ML and molecular engineering,
and explicitly requested that the negotiated design be documented and improved.
This scope must remain recoverable without reconstructing the conversation.

## Evidence and current status

R01 records the complete researcher statement and the agreement to iterate in
developer-guide documents. N01–N13 are captured; Q01–Q10 and interpretations
I01–I05 remain open. Only the discussion process G01–G03 is explicitly confirmed.
No algorithm, provider, scientific result contract or source layout was selected.
Verification concerns document/source inspection, not scientific execution.

R02 audits all thirteen needs and earlier assistant proposals, corrects N07/N13
wording and records interpretations I06/I07, proposed extensions P01–P10 and
refined/open questions Q01–Q12. The supporting method/tool and recent-research
review cites 29 primary paper/documentation references and fourteen immutable
repository/license snapshots. This is a targeted scoping/source review, with
publication types and limitations explicit. No scientific benchmark, model
download, third-party installation or runtime qualification was performed.
No new proposal was recorded as an agreed objective or method choice in R02.

R03 records Diego's acceptance of P01–P10 and the traditional method families,
while explicitly retaining open-ended objective exploration and multiple
conceptual approaches/applications. [OBJECTIVES.md](../OBJECTIVES.md) and the
[responsibility matrix](../COMPONENT_RESPONSIBILITIES.md) distinguish accepted
goals from provider operations, adoption and executed scientific evidence.
TopoMT owns cryptic-pocket detection, BindingMT binding energetics, ElastNetMT
reusable ENM work, and general landscape/state/kinetic work is coordinated with
LandscapeMT. Its owning coordination issue is uibcdf/landscapemt#1; no source
changes or PR were made there. Catalog receiving/upkeep belongs to uibcdf/allomt#4.

G04–G07 record accepted breadth, operation ownership, continued exploration and
Discussions curation. The previous recommendation to focus discussion on a
subset is superseded. A later implementation increment does not restrict global
objectives. Software architecture, APIs, backends and priorities remain open;
acceptance of method families does not waive the permissive licensing criterion.

The first commissioned P03 increment compares equilibrium binding under two
partner-site occupancies. It records coupling free energy, uncertainty and
reciprocal closure for compatible binding estimates. The published M4 data
exercise one path per probe, and the published Aurora A data exercise both
paths with four separately estimated affinities. The conformational population
increment compares supplied state estimates across an intervention and
assembles compatible design evidence. The kinetic increment adds comparisons
of supplied directed rates and dwell times. Trajectory-derived states, barriers
and kinetics retain their provider coordination.
[Equilibrium coupling contract and replays](../thermodynamic_coupling.md) ·
[Conformational population shifts](../state_populations.md) ·
[Conformational kinetics](../state_kinetics.md)

The first P05 conformational selection increment applies population and
kinetic requirements to individual candidates in a declared context.
[Conformational candidate selection](../conformational_selection.md)

Joint selection applies functional and conformational criteria to the same
candidate exposure, with an explicit check on the shared receptor context.
[Joint candidate selection](../allosteric_selection.md)

The dose selectivity increment compares the target with declared comparator
receptors at each tested concentration and reports the supported candidates
and exposures.
[Dose selectivity](../dose_selectivity.md)

The first P06 planning increment chooses costed measurements that could
resolve the design criteria at declared exposures.
[Measurement planning](../measurement_planning.md)

The first P07 decision panel compares joint eligibility with the functional
baseline under frozen reference objectives and preserves abstention.
[Design decision panel](../decision_panel.md)

The P07 tested-dose panel checks cross-activity, abstention and agreement
against a matched target-only baseline in multiple receptor cohorts.
[Dose selectivity panel](../dose_decision_panel.md)

The P04 rescue increment evaluates reference restoration and unmodulated
function alongside epistasis in matched double-mutant cycles.
[Functional mutation rescue](../mutation_rescue.md)

The next P04 increment evaluates reduced sensitivity to positive and negative
modulators with matched unmodulated probe-function checks.
[Functional mutation sensitivity](../mutation_sensitivity.md)

The N12/P09 assembly increment compares ordered interventions while
retaining the scientific meaning of the declared assembly fractions.
[Assembly distributions](../assembly_distributions.md)

The next N12/P09 increment tests an assembly-only functional prediction and
retains incompatibility between function and assembly measurements.
[Assembly and functional evidence](../assembly_function.md)

The assembly selector applies declared assembly and optional functional
criteria to measured candidate exposures.
[Assembly objectives](../assembly_selection.md)

The P06 planning extension identifies measurements for unresolved assembly
exposures and tests their effect on selection with matched controls.
[Assembly measurement planning](../measurement_planning.md#plan-measurements-for-assembly-candidates)

The P01/P07/P08 panel compares accessibility and same-frame route criteria
against frozen structural references and analytic controls. The structural
calls agreed for glucokinase and SHP2. The controls differentiate
noncoincident observations from missing route evidence.
[Pocket decision panel](../ensemble_site_panel.md) ·
[AlloMT #23](https://git.uibcdf.org/MolI/allomt/issues/23)

The occupied-site panel tests a published Abl relay geometry within cases
that meet experimental pocket availability. It compares the same decisions
against the availability baseline and preserves the missing helix endpoint.
[Occupied-site route panel](../occupied_site_routes.md) ·
[AlloMT #24](https://git.uibcdf.org/MolI/allomt/issues/24)

The relay comparison evaluates the complete paths, their shared edge and
accessibility on the same occupied Abl frames. It keeps the experimental
cohort separate from contact controls that test upstream coverage and
disagreement.
[Complete-route comparison](../ensemble_site_relay_panel.md) ·
[AlloMT #25](https://git.uibcdf.org/MolI/allomt/issues/25)

## What was refuted

No scientific method or architecture was evaluated and rejected in R01. The
earlier seed scope and examples do not constrain the newly stated needs.

## Scope and exclusions

This issue owns the ongoing design conversation and its documents. The first
bounded scientific workflow was accepted under uibcdf/allomt#2. Repository and
member receiving remains under uibcdf/allomt#1. Provider changes retain their
owning issues. Capturing a need keeps it available for later implementation
decisions.
[First workflow closeout](../archive/first_scientific_workflow.md#technical-closeout)

## Acceptance criteria

- All researcher-stated needs are faithfully recorded and can be traced to a round.
- The reading path exposes current needs, questions, proposals and agreements.
- New rounds update the relevant documents and preserve significant rationale.
- Methods, API, priorities and architecture are marked according to their actual
  discussion status; confirmed choices are not inferred from assistant suggestions.
- Local report metadata, links and generated indexes remain consistent.

This theme stays active while the design is being negotiated.

On 2026-12-05 Diego chose to resume development with an application pilot
after publishing the checkpoint. The pilot system and question were open
at the checkpoint.
[Decision record](../DESIGN_DISCUSSION.md#r09--resume-with-an-application-pilot-2026-12-05)

On 2026-12-12 the assistant used [Aurora A](../aurora_a_tpx2_pilot.md)
as an exploratory case after the request to continue. The researcher
has yet to select a prediction tolerance or a subsequent system.
[Pilot scope](https://git.uibcdf.org/MolI/allomt/issues/30)

In the [follow-up](../aurora_a_transfer_validation.md), both predictions
improved over baseline and missed the assistant's exploratory accuracy
limits. Q02 remains open for a decision-specific margin and independent
confirmation with a matched reporter.
[Comparison scope](https://git.uibcdf.org/MolI/allomt/issues/31)

The [R12 comparison](../aurora_a_response_scales.md) found different
answers for absolute and relative changes in activity. Record the endpoint
and the scale for future Q02 decisions. The choice of assay and acceptable
prediction error remains open.
[Rate comparisons](https://git.uibcdf.org/MolI/allomt/issues/32)

The [R13 operation](../response_scales.md) provides a reusable check
of assay compatibility and response predictions across preparations.
The assay, calibration and tolerance for a new study remain open.
[Implementation scope](https://git.uibcdf.org/MolI/allomt/issues/33)

The [R14 panel](../response_transfer_panel.md) distinguishes meeting an
accuracy limit from improving on the target control. Q02 remains open
on a decision-specific improvement and its uncertainty.
[Study scope](https://git.uibcdf.org/MolI/allomt/issues/34)

The [December 26 checkpoint](../CHECKPOINT.md#resume-with-a-concrete-study)
identifies the missing paired measurements for Q02. The separate
[1SUX review](../site_recovery_references.md) found that allowing
subunit exchange changed the winning pocket under both reference
definitions. The [dimer comparison](../interface_site_recovery.md)
now makes a hit on each subunit an optional criterion. In the
[four-family follow-up](../subunit_recall.md) no higher minimum
improved the weaker side while retaining all top-three matches.
In the [distance comparison](../interface_distance.md), the hemoglobin
miss persisted while the transthyretin decision depended on the
contact definition. The [tafamidis comparison](../tafamidis_poses.md)
reproduced the rank decisions across four ligand positions with fixed
protein coordinates. The [protein comparison](../ttr_protein_alternates.md)
preserved the switch at 4 Å for all 24 complete single-residue changes.
At the other distances, the size of the reference and a tie across
the rank cutoff affected recovery. Report both when assessing whether
the selected coverage answers the question.

Under [#41](https://git.uibcdf.org/MolI/allomt/issues/41), the
[peptide comparison](../aurora_a_partner.md) separated a change of
receptor geometry from mechanical coupling to mobile TPX2. The
primary decrease fell below the matched median at both cutoffs.
The [six provider checks](../ECOSYSTEM.md#aurora-a-and-tpx2)
document reuse for this study. The choice of a functional reporter
and the evidence needed for a mechanism remain open.

[R15](../METHOD_AUDIT.md) reviews method breadth and the
[simulation budget](../simulation_budget.md). The researcher requested
a broader approach and a resource assessment. The proposed first
forecast is a working choice under [#54](https://git.uibcdf.org/MolI/allomt/issues/54).
Keep Q05, Q06, Q10 and Q11 open.
