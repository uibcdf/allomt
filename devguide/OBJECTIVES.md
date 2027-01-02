# Scientific objectives

**Current agreement:** discussion round R03, 2026-11-15.
**Scope:** broad, open-ended exploration of allostery and its applications.
The [R18 work](nmr_model_discrimination.md) implements scoped NMR and
model-discrimination operations under #95. Numerical implementation, original
method completeness and molecular qualification are separately reported;
accepted objectives and model plurality remain unchanged.
**Owner record:** [AlloMT #3](https://github.com/uibcdf/allomt/issues/3).

AlloMT is intended to be a versatile and powerful scientific multitool for
predicting, characterizing, understanding and engineering allostery. Drug design
is a major application; the design must accommodate multiple scientific questions,
conceptual approaches, representations, interventions and workflows. Objective
exploration remains open to further needs and applications.

## Accepted objectives and scientific breadth

The commissioned [R17 work](sequential_validation.md) adds observed hypothesis
updates, robust experiment choice and uncertainty/support controls. Its molecular
reproductions and provider limits are implementation evidence, not new limits
on the scientific objectives. The preceding [R16 work](predictive_planning.md) adds evidence assembly,
discriminating experiments and controlled validation under the accepted
objectives. The example likelihoods, systems and thresholds remain study
choices; observed negative results and missing inputs retain their scope.

The original researcher needs [N01–N13](RESEARCHER_NEEDS.md) remain the source of
the initial vision. Diego accepted all ten additional objective classes P01–P10
in R03. Their detailed register retains its historical filename
[PROPOSED_EXTENSIONS.md](PROPOSED_EXTENSIONS.md), but their status is now
**accepted scientific objectives**, with implementation responsibilities allocated
across the ecosystem.

The resulting scope includes:

- discovery and assessment of allosteric sites/regions, including opportunities
  exposed by alternative conformations;
- reported ligands, biological/experimental knowledge and evidence comparisons;
- functional profiles, mechanisms, communication hypotheses, energetic/kinetic
  coupling, dynamics, disorder and condition dependence;
- mutation, epistasis, rescue, resistance and molecular-association questions;
- simulation/experimental proposals, information-based analysis, active learning
  and scientific validation;
- conformation-selective, bifunctional, peptide and other molecular-design
  objectives, selectivity and developability constraints;
- native scientific algorithm development and qualified reuse of physical,
  statistical, information-theoretic, experimental and ML/AI methods.

This list can grow. It is not a closed ontology or a requirement that every
operation follow one pocket-to-ligand, perturbation-response, network-path,
thermodynamic-cycle or other universal scheme. Each scientific operation can
use the assumptions, quantities and evidence appropriate to its purpose.

## Scientific ambition through ecosystem composition

An objective can be in AlloMT's scientific scope while a reusable constituent
operation belongs to another component. For example, TopoMT detects cryptic
pockets and BindingMT estimates/calculates binding energies. AlloMT poses the
allosteric question, combines relevant outputs and develops the corresponding
allostery-specific analysis, interpretation and design criteria.

[COMPONENT_RESPONSIBILITIES.md](COMPONENT_RESPONSIBILITIES.md) allocates these
responsibilities, including ElastNetMT and the new LandscapeMT. Native research
on generic provider capabilities is coordinated in that provider; native
allostery-specific methods remain a substantive AlloMT development direction.
Composition does not reduce AlloMT to a fixed pipeline or a thin collection of
external command wrappers.

## What acceptance establishes

Acceptance establishes the objectives and their broad scientific relevance.
It does not declare every provider operation implemented, select a third-party
package/model, waive the requested permissive-license criterion, define a public
API or establish scientific/runtime qualification.

The surveyed traditional method families are accepted as relevant to explore.
Generic ENM, landscape, pocket and binding work keeps its owning component.
Method-specific contracts, compatible inputs and received evidence are negotiated
when concrete integrations are needed; they do not gate further objective exploration.

## Continuing exploration and later implementation

[R22](measurement_value.md) contributes to P03/P06/P07/P08 by testing
readout selection in distinct held-out dates, preserving marginal evidence
in dependence scenarios and fitting absolute two-state activity with
bounded normalized fractions. Independent molecular validation remains open.

[R21](paired_evidence.md) advances P03/P06/P07/P08 through matched-experiment
calibration, observed plan verification and simultaneous assembly constraints.
The selection of LacI constructs measures a declared assay signature. It
leaves general mechanism inference open.

[R20](evidence_calibration.md) adds empirical outcome forecasting and compares
NMR, route and assembly predictions against specific alternatives within
P03/P06/P07/P08. Missing categories, matched functional data and independent
perturbations guide the next validation cases.

[R19](nmr_functional_validation.md) adds operation-specific NMR interpretation,
sign epistasis, dependent observation updates, forecast decomposition and paired
route masks for P03/P04/P06/P07/P08. These executed increments do not equate
chemical-shift correlation, binding reporter response and graph sensitivity with
one universal allostery measure. Assignment integrity, empirical calibration and
matched functional evidence constrain the current cases, not the accepted goals.

The [R15 method audit](METHOD_AUDIT.md) reviews actual coverage and
suggests inexpensive controls for complementary mechanisms. Resource
constraints guide the order of testing while the objectives stay broad.

Keep eliciting goals and exploring different applications and conceptual routes.
The first bounded implementation increment closed under
[AlloMT #2](https://git.uibcdf.org/MolI/allomt/issues/2). Continue choosing
examples and increments within the broad product scope. The exploratory
[Aurora A pilot](aurora_a_tpx2_pilot.md) and its
[two additional comparisons](aurora_a_transfer_validation.md) exercise P03 and P07.
The [rate comparison](aurora_a_response_scales.md) extends this exercise
to catalytic outcomes. The [response scale operation](response_scales.md)
generalizes the comparison while leaving the choice of tolerance to the
study. The [M4, mGluR2 and PKM2 comparison](response_transfer_panel.md)
tests that approach on three more endpoints. Further priorities remain open in the
[design issue](https://git.uibcdf.org/MolI/allomt/issues/3).

Keep resource discovery open through the [Discussions catalog process](discussions.md).
Catalog interest, goal acceptance, provider ownership, tool adoption and executed
evidence are independent statements. Record agreements and revised interpretations
in [the discussion history](DESIGN_DISCUSSION.md).
