# Initial roadmap

1TCD study planning has resumed with the public source operations and example
delivered by ElastNetMT. The proposed next step is a fixed-pocket comparison
against the mapped 1SUX interface site to inform the first scientific contract.
[ElastNetMT handoff](https://git.uibcdf.org/MolI/elastnetmt/issues/10#issuecomment-12519) ·
[1TCD restart plan](research/1tcd_study_plan.md#resuming-the-study)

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

### Later first scientific contract

Owner: [AlloMT #2](https://git.uibcdf.org/MolI/allomt/issues/2).

Select one concrete allostery question, a representative input, an appropriate
method and the smallest useful output. Specify interpretation, assumptions,
uncertainty, provenance, units and correspondence through the actual workflow.
Inspect reusable provider APIs and link missing capabilities to their owners.
No first method, public API, source-module layout or generalized plugin/result
architecture is selected yet. This later implementation choice does not gate
further objective exploration or define the complete scientific scope.

## W2: first reproducible scientific increment

When a concrete increment is commissioned and its contract selected, implement
its reusable operation, example and meaningful numerical/scientific checks.
Keep dependency acquisition, optional
execution, saved-result reading and attribution scoped to the implemented use.
Record installed-provider and scientific evidence separately from source tests.
Create an owning implementation issue when the accepted method is concrete.

## Later integration and delivery

Assess visualization, additional mechanisms/methods, portable results, scientific
benchmarks and distribution when actual workflows justify them. A first public
release needs its own reviewed version, package plan and installed-artifact
evidence. No package publication or additional scientific campaign is authorized
or claimed by this roadmap.
