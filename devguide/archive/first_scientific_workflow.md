---
summary: Deliver reusable allosteric site assessment for pharmacophore-guided design.
issue: uibcdf/allomt#2
status: resolved
opened: 2026-11-15
closed: 2026-12-02
verification: reproduced
area: [scientific-design]
guard: tests/test_design_workflow.py
normative:
blocked_by: []
supersedes: []
---

# First scientific workflow

AlloMT #2 delivered the first reusable tools for investigating candidate allosteric
sites during molecular design. R07 places the tool contract and provider
handoffs first. The 1TCD material supplies reference cases for development and
validation. AlloMT's broader objectives and the design discussion remain under
AlloMT #3. [AlloMT #2](https://git.uibcdf.org/MolI/allomt/issues/2) ·
[R07 direction](../DESIGN_DISCUSSION.md#r07--tools-for-pharmacophore-guided-allosteric-design-2026-11-29) ·
[Accepted objectives](../OBJECTIVES.md)

## Technical closeout

The bounded workflow and its provider boundaries are accepted for the documented
MVP cases. The installed replay verified the mapped BTS control, the selected
TcTIM site, the deposited chemistry and correspondence errors, the empty
shortlist, and the three held-out structural cases. The installed M4 replay
retained the candidate and site through receptor preparation, native hypothesis
generation, pose evaluation and the functional decision. It returned 64
unmatched evaluations and an unresolved decision with the assay intervals.
[Acceptance cases](../ROADMAP.md#mvp-closure-work-plan) ·
[Installed MVP receipt](../validation/mvp_isolated_execution.json) ·
[Ranked handoff receipt](../validation/tctim_ranked_handoff_execution.json) ·
[Installed M4 handoff receipt](../validation/m4_design_handoff_execution.json)

The exact closure review reran 176 source tests at `ef06360`. The design
workflow, site assessment and pose evaluation have durable regression tests.
Hosted compatibility and member policy execution remain tracked by AlloMT #1.
[Integrated workflow tests](../../tests/test_design_workflow.py) ·
[Site assessment tests](../../tests/test_site_assessment.py) ·
[Pose evaluation tests](../../tests/test_pose_evaluation.py) ·
[Member receiving](../ADMISSION.md#remaining-member-receiving-route)

## Provider handoff and first-workflow planning

ElastNetMT reported its source handoff on 2026-11-29. That handoff provides
mapped PRS, DFI/DCI, ESSA and APOP-style outputs for fixed TopoMT pockets. The
1TCD archives can test whether the consumer preserves source and receiver
identities and handles coverage across chains. The 1SUX example provides an
optional structural reference for later site-recovery checks.
[Provider response](https://git.uibcdf.org/MolI/elastnetmt/issues/10#issuecomment-12519) ·
[1TCD reference protocol](../research/1tcd_study_plan.md)

## What

The first operation assesses the modeled response at a caller-defined
functional region to perturbation of a candidate site in a receptor state. It also
provides the mapped site needed for pharmacophore modeling. The caller may use a
known site, a manual selection or pockets obtained from TopoMT. This supports
comparing design sites and examining a single site of prior interest.

### First result contract

| Input or result | Required meaning |
| --- | --- |
| Prepared receptor | Identify the molecular source, assembly, frame and chemical state. Record atom and residue correspondence when selections are projected to a model or transferred across preparations. |
| Site and functional reference | Preserve the original site identifier and receptor atom selection, the functional region of interest and the actual ENM source and receiver atoms. Retain the receptor context needed for chemical features, including whole contributing groups where appropriate. |
| Mechanical evidence | Use public ElastNetMT PRS to retain the direction of the query from site sources to functional receivers. A first profile can include DCI relative to a declared baseline source population. Record method, settings, normalized quantity, contributing pairs and unsupported values. Preserve the origin and meaning of any supplied ESSA, APOP or geometry evidence. |
| Pharmacophore handoff | `capture_site_features` sends the prepared source and mapped receptor selection to `pharmacophoremt.modeler.get_features`, with the same frame and chemical state. `generate_site_pharmacophores` validates the feature-to-atom correspondence in the emitted complementary hypotheses. |

Report overlaps with the functional region, unmapped groups, undefined
mechanical responses and missing chemical preparation as observable outcomes.
Keep donor/acceptor recognition and direction hypotheses with their provider
provenance. Functional activation, inhibition and potency require evidence for a
declared intervention and endpoint. [Component responsibilities](../COMPONENT_RESPONSIBILITIES.md)

## How

1. Implement the mapped site-to-functional-region assessment and retain the
   original receptor selection. Verify source and receiver direction, assembly,
   off-diagonal response, overlap and unsupported input on small controls.
2. Connect the selected site to PharmacophoreMT using its public prepared-receptor
   inventory and projection or bounded generation tools. Retain atom identities
   from the receptor through the emitted hypotheses. Use a selected provider
   profile with declared geometry choices and preparation requirements.
3. Retain the result when a provider evaluates an externally prepared pose
   against the allosteric site hypothesis. PharmacophoreMT owns alignment and
   screening against pharmacophore hypotheses. BindingMT owns docking and
   binding evaluation. A measured or predicted functional effect has its own
   endpoint and evidence. [Placed-pose evaluation](#evaluating-placed-candidate-poses)
4. Compare modeled responses to perturbing the same site in two prepared
   receptor states. Preserve the correspondence of the site and functional
   region. Use the paired result as mechanical evidence for the allosteric
   design question. Coordinate general state or ensemble preparation with
   LandscapeMT. [Paired response](#comparing-allosteric-response-across-receptor-states)
5. Prioritize the same candidate sites for a declared functional region over
   a grid of model settings on one receptor state. Preserve the eligible
   comparison cohort and report coverage and rank ranges.
   [Site prioritization](#prioritizing-sites-for-a-functional-region)
6. Interpret the direction of functional modulation when comparable endpoint
   observations are available for a declared intervention and probe. Preserve
   the baseline response, the intervention-only effect and the uncertainty.
   [Functional comparison](#assessing-probe-dependent-functional-modulation)
7. Test whether the response to a specified directional perturbation agrees
   with an aligned structural change at mapped functional receivers.
   [Directional motion comparison](#comparing-a-site-perturbation-with-structural-motion)
8. Compare the same candidate perturbations at the functional region and
   controls across network settings. Carry a chosen site through a matched
   model comparison and retain its original selection for the handoff.
   [Candidate comparison workflow](#comparing-candidate-sites-against-control-regions)
9. Compare contact-supported residue routes from the chosen site to the
   functional region on aligned nodes. Test whether masking an interior
   residue discriminates between supported alternatives.
   [Communication hypotheses](#comparing-communication-routes-and-perturbations)
10. Run ranked candidate comparison and communication in one workflow. Check
    recovery against frozen structural references on distinct protein families.
    [MVP workflow and replay](#mvp-workflow-and-structural-evaluation)

Use the [scientific scope](../SCIENTIFIC_SCOPE.md) and provider contracts for
units, selections, provenance, uncertainty and unsupported outcomes. Issue #2
tracks the first increment. Later feature generation, conformation selectivity
and multivalent designs can be developed under their own concrete contracts.

## Why

Candidate designs need a region with a traceable mechanical relationship to
the functional question and a chemical hypothesis suitable for testing molecules.
The tool should expose why a site is carried forward, how the prepared atoms
map to the hypothesis and what evidence remains to test for each molecule.

## Using the site assessment

Supply one prepared `system`, its original atom-to-group map, candidate atom
indices from that same system and the functional atom selection. Obtain
`response` through the ElastNetMT model's `perturbation_response` operation or
reopen a saved result with `PerturbationResponse.load`. `source_id` identifies
the exact preparation, for example by artifact hash. Use the same atom order and
frame for the supplied result and molecular input. AlloMT checks the frame and
original node/group correspondence. The caller establishes source provenance.

```python
import molsysmt as msm

from allomt import ReceptorContext, assess_sites

receptor = ReceptorContext(
    source_id=prepared_source_id,
    assembly=assembly_label,
    atom_groups=tuple(msm.get(system, element="atom", group_index=True)),
    structure_index=frame_index,
    chemical_state="reference",
)
assessment = assess_sites(
    response,
    receptor=receptor,
    sites={label: pocket.atom_indices for label, pocket in topography.items()},
    functional_atoms=functional_atoms,
)
```

A known site can be passed directly by its original receptor atom indices.
Existing modeled atoms retain their identities. Other atoms project to the
available model atoms of their molecule-wide group. This preserves residues
with repeated author labels on different chains. The profile retains the
input selections, projected atoms, missing mappings and overlaps. Raw and
normalized PRS means omit same-atom pairs. Each mean records its contributing
pair count. Undefined values appear as `None`.

To request DCI, pass `dci_baseline_sources` with the original atom indices of
the intended source population. Its membership must agree with the supplied
response. ElastNetMT calculates the dimensionless DCI ratio using its RMS
definition, including the diagonal. Preserve the same mapped source population
when comparing DCI across contexts. For paired PRS changes, use ElastNetMT's
`summarize_prs_robustness` on the matched responses and report each assessment's
coverage. Comparable raw changes require matching force and spring conventions.
Optional `SiteScore` records carry named geometry or spectral scores, units and
provenance on the same site IDs. Preserve the comparison cohort in the
provenance for standardized scores.

The AlloMT API consumes already available Python result objects and native
indices. The surrounding application controls provider acquisition and
execution. The implementation preserves provider attribution, cutoff units
and dimensionless score definitions, with validation of correspondence across
inputs at the point of interpretation.

## Prioritizing sites for a functional region

Create an assessment per elastic-network configuration with the same prepared
receptor, candidate atom selections and functional atom selection. Supply the
candidate selections from TopoMT or the caller. A configuration can vary the
cutoff, number of retained modes or other declared network settings. Use the
same original receptor atom indices for each run.

```python
from allomt import assess_sites, prioritize_sites

assessments = {
    label: assess_sites(
        response,
        receptor=receptor,
        sites=site_selections,
        functional_atoms=functional_atoms,
        site_scores=complementary_evidence,
    )
    for label, response in responses_by_configuration.items()
}
priorities = prioritize_sites(assessments)

for configuration in priorities.configurations:
    for entry in configuration.sites:
        print(
            configuration.label,
            entry.site.site_id,
            entry.rank,
            entry.mean_normalized_prs,
            entry.site.scores,
        )
```

Each candidate's score is the mean of its normalized PRS means at the modeled
receiver atoms common to every configuration. Receivers have equal weight.
Each receiver mean uses all finite off-diagonal pairs with the site's modeled
sources. A score requires at least one pair per receiver and complete finite
coverage of all those pairs. `receiver_atoms` records the common receptor
indices. The assessment retains the original selections, projection gaps and
overlaps. Partial projection to the modeled source or receiver axis remains
visible in each result.

All configurations rank the same candidates by decreasing score. A candidate
needs a score in every configuration and the same modeled source atom set in
each. Exact ties share rank and keep input order within the tie. `rank_ranges`
reports the best and worst positions over the supplied settings.
`unranked_sites` records `insufficient_coverage` or `different_source_atoms`.
Unranked entries appear after ranked entries and retain any available scores.
An empty common receiver set leaves every site unranked.

Optional `SiteScore` entries can carry the provider's ESSA pocket mean shift,
APOP score or another measurement, each with its definition, unit and provenance.
These values accompany the PRS rank as complementary evidence. Use
`entry.site.site_id` and its configuration's assessment to call
`capture_site_features` on the same prepared receptor. Rank ranges describe
sensitivity to the tested configurations. A prediction of activation or
inhibition needs evidence for a specific intervention and functional endpoint.

## Comparing candidate sites against control regions

Use `compare_site_regions` when selecting candidate perturbations that elicit
a stronger mechanical response at a functional region than at declared control
regions. Supply the same labeled ElastNetMT PRS responses and original site
selections for all regions. Select controls appropriate to the hypothesis,
considering the receiver count, spatial relation to the site and structural
context. The functional and control receiver sets must be disjoint.

```python
from allomt import compare_site_regions

comparison = compare_site_regions(
    responses_by_configuration,
    receptor=receptor,
    sites=site_selections,
    functional_atoms=functional_atoms,
    control_regions={"reference region": control_atoms},
    site_scores=complementary_evidence,
)
```

Each region uses its common modeled receiver set and gives equal weight to
those receivers. Each contrast is the dimensionless normalized PRS mean at the
functional region minus the mean at a control in the same configuration.
`comparison.functional` retains the response-only ranking, and `controls`
retains each control's assessment. Each site in `comparison.sites` keeps the
per-configuration responses and contrasts and the original receptor selection.
When all comparisons have finite coverage and matched sources across settings,
`contrast_range` records the smallest and largest differences. The list is
ordered by the smallest difference, largest first, followed by incomplete
cases. A positive lower bound indicates stronger modeled response than every
declared control over the tested configurations. Interpret the range as
sensitivity to those controls and model settings.

The [runnable 1TCD example](../../examples/compare_site_hypotheses.py) reads the
archived TopoMT atom selections and ElastNetMT responses. For each site it prints
the response-only rank range and the preferential response range. It checks
the selected site's full-versus-relaxed response with `compare_site_states`
and carries the original selection forward for the pharmacophore handoff.
BindingMT remains the owner of binding calculations. The example uses geometric
receiver controls to verify software behavior. The [reference study protocol](../research/1tcd_study_plan.md)
defines the independent structural and functional references for a scientific
evaluation.

```bash
python examples/compare_site_hypotheses.py /path/to/report.json --chain A
```

Both chains were replayed using 18 full-dimer PRS archives, two control regions
per chain and the same 23 candidate selections. Independent calculations on the
raw archived normalized matrices verified 504 contrasts, the ordering and the
visible incomplete coverage. The analytic test also exercises a ranking reversal
and a candidate with a missing control observation.
[Regional contrast tests](../../tests/test_site_regions.py)

## Generating pharmacophores from an assessed site

Use the same prepared `system` that supplied the assessment's atom indices.
Pass its exact source identity and the site identifier. Feature capture
preserves every selected site atom, including atoms outside the ENM. AlloMT
checks that the provider inventory covers the same atom set, frame and chemical
state. Source identity and preparation provenance are caller declarations.

```python
from functools import partial

from pharmacophoremt.modeler import from_receptor_features, get_features

from allomt import capture_site_features, generate_site_pharmacophores

features = capture_site_features(
    system,
    assessment,
    site_id=assessment.sites[0].site_id,
    source_id=prepared_source_id,
    capture=get_features,
    families=["hb donor", "aromatic ring"],
)
result = generate_site_pharmacophores(
    features,
    generate=partial(
        from_receptor_features,
        receptor_profile="donor_aromatic_faces",
        donor_distances=["2.8 angstrom"],
        aromatic_distances=["3.5 angstrom"],
        radius="1 angstrom",
        max_hypotheses=8,
    ),
)
```

Reuse `features` with other provider settings when comparing alternatives.
`result.models` contains native PharmacophoreMT hypotheses and `result.report`
contains the selection, geometry choices and enumeration evidence reported by
the provider. `result.complete` describes enumeration under the selected
profile. A finite budget can produce a partial set. An inventory with no
supported features retains the provider's empty outcome. For every generated
interaction, AlloMT checks the receptor frame, chemical state and atom mapping.
Positive interactions also retain their exact source feature identity. Preserve
the returned site and its assessment when comparing candidate molecule poses.

The caller supplies the provider callables and sets the unit-bearing parameters.
Provider diagnostics, quantity handling, feature detection and hypothesis
enumeration run in PharmacophoreMT. The AlloMT boundary validates correspondence
across the returned native objects. Chemical-preparation errors propagate from
the provider. Use the source development environment described below to replay
the example.

## Prepared 1TCD protein handoff

The 1SUX BTS contacts within 4 Å reproduce the three reference residues in
the design manifest. The `as_deposited` chain map transfers A Arg71, A Phe75
and B Tyr102 to the 1TCD dimer. The replay uses their 34 observed atoms and
the six declared functional Cα atoms. [Design manifest](../validation/design_panel.json)

MolSysMT applies one explicit peptide chemical template to each observed
chain and merges the prepared chains in their original coordinates. The
observed segments are A Lys4–Lys251 and B Ser3–Lys251. The deposited structure
marks A Ser3 as missing. The template for each observed segment declares HIE for
histidines, ammonium at its N terminus and carboxylate at its C terminus.
These are chemical choices for this replay. Template application matches the
existing covalent graph and supplies its complete chemical state. The reopened
H5MSM retains all 3,818 deposited protein atoms in the same order and their
exact coordinates. The preparation uses stored hydrogen counts.

The full-mode Cα GNM at 10 Å supplies 497 modeled nodes. AlloMT projects
the three site residues to three sources and reports PRS and DCI for each of
the six functional atoms. PharmacophoreMT recognizes the complete Phe75 and
Tyr102 rings. The aromatic-only request through `donor_aromatic_faces`
enumerates four hypotheses under a budget of eight. Each hypothesis contains
two aromatic interaction sites. All four reopen through the provider's native
JSON loader with their receptor atom indices and source-feature references
intact. The unprepared protein selection from the deposited PDB exercises
the same AlloMT handoff and retains MolSysMT's incomplete-connectivity
diagnostic. [Execution receipt](../validation/tctim_protein_handoff_execution.json)

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/replay_tctim_handoff.py \
  --structures /path/to/pinned-structures --output /path/to/new-replay
```

Use `1TCD.pdb` and `1SUX.pdb` matching the design manifest. The example checks
their hashes, writes the prepared receptor and the native models, and saves
the site mapping, mechanical evidence, enumeration and diagnostic in
`handoff.json`. The recorded run used an installed AlloMT wheel outside the
checkout with the recorded provider sources in a Python 3.14 development
dependency environment. The output demonstrates the handoff of the declared
BTS site. [Replay example](../../examples/replay_tctim_handoff.py)

### Ranked and empty shortlist handoffs

Use the TcTIM state-design replay to supply the ranked selections and their
qualification decisions. The handoff checks the structure and manifest digests,
the functional selection and the selected footprint before preparing the
receptor. It maps every selected deposited atom to the prepared protein,
checks the complete atom and coordinate correspondence, and uses the same
prepared assessment for the BTS and ranked sites. The `shortlists` block in
`handoff.json` retains both objectives, model configurations, controls,
candidate decisions and the exact site selection. If the supplied ranking
report includes a mechanism, its original site and communication axes are
retained with the deposited atom indices.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
python /path/to/allomt/examples/prioritize_site_states.py \
  --structures /path/to/pinned-structures --case tctim \
  --minimum-site-group-coverage 0.8 --residue-control-tolerance '0.4 nm' \
  --design-shortlists --explain-site POC-16/1 --output /work/tctim-shortlists.json && \
python /path/to/allomt/examples/replay_tctim_handoff.py \
  --structures /path/to/pinned-structures --shortlist-report /work/tctim-shortlists.json \
  --output /work/tctim-handoff
```

The residue-selectivity objective reproduced the previous four eligible sites
and chose `POC-16/1` first. The handoff retained its 14 atoms, seven modeled
sources, six receivers and 12 state/configuration communication annotations
from the ranking report. PharmacophoreMT returned `no_supported_features` with
zero hypotheses under the declared aromatic profile. This result records the
feature coverage of the chosen footprint. The joint regional-and-residue
objective recorded `no_eligible_site`; all 23 candidates had a score at or
below a declared bound. The report retains those bounds and the failed
criteria for each candidate, including the regional selectivity criterion for
`POC-16/1`. This objective performs no feature capture. The BTS reference
still yields four native hypotheses with traceable atom identities.

The missing-index and repeated-index controls in the selected footprint both
stop before any native models are written. An empty shortlist that retains
eligible decisions also fails input validation. The receipt records the
ranking input and wheel hashes, executed settings and observed outcomes.
[Ranked handoff receipt](../validation/tctim_ranked_handoff_execution.json) ·
[State mechanism receipt](../validation/state_mechanism_execution.json)

## Evaluating placed candidate poses

Supply a finite collection of prepared `CandidatePose` inputs in the original
receptor coordinates. The explicit receptor source and frame must agree with
the assessment. Each ligand has its own selection, frame and chemical state.
The caller establishes the coordinate correspondence before evaluation.

```python
from pharmacophoremt.screening import PoseEvaluator

from allomt import CandidatePose, evaluate_site_poses

evaluation = evaluate_site_poses(
    result,
    [CandidatePose("candidate A", "pose 0", prepared_ligand)],
    receptor_source_id=prepared_source_id,
    receptor_structure_index=assessment.receptor.structure_index,
    evaluator=PoseEvaluator,
)
```

Each `PoseEvaluation` keeps the candidate ID, pose ID and hypothesis ID and
index. Its native `result` contains `status`, `fit_value`, ligand atom
assignments with unit-bearing distances, missing essential sites and any
excluded volume clashes. For an assignment, use the row's hypothesis index
and the assignment's site index to read the original receptor atoms from
the model's interaction metadata. The enclosing result retains the site and
mechanical assessment along with the complete provider report. Read
`evaluation.pharmacophores.complete` and the enumeration report to determine
hypothesis coverage. Empty hypothesis sets yield no evaluated pairs.

The caller supplies a `PoseEvaluator` factory, optionally configured with
explicit tolerances. Provider calculation errors propagate as exceptions.
AlloMT checks the hypothesis and pose identities at the composition boundary.
The fit value measures pharmacophore geometry in the declared frame. Binding
and modulation use evidence for those endpoints.

## Comparing allosteric response across receptor states

Use `compare_site_states` when asking whether perturbing the same site in two
receptor states changes the modeled response at a declared functional region.
Supply live or reopened ElastNetMT PRS results. Specify the site and region
using original atom indices on the reference receptor and supply their explicit
atom correspondence to the member receptor. The map must cover both selections
and all reference PRS sources and receivers. Extra map entries are optional.

```python
from elastnetmt import summarize_prs_robustness

from allomt import compare_site_states

comparison = compare_site_states(
    reference_prs,
    member_prs,
    reference_receptor=reference_context,
    member_receptor=member_context,
    site_id="candidate pocket",
    site_atoms=reference_site_atoms,
    functional_atoms=reference_functional_atoms,
    atom_map=reference_to_member_atoms,
    summarize=summarize_prs_robustness,
)
```

The two inputs must be self-normalized and use the same recorded model type,
cutoff, spring convention and boundary convention, with an equal number of
retained positive modes. Both complete PRS axes must agree under the atom map.
The mapped site sources and functional receivers must also agree after projection
and each contain at least one atom. Incompatible inputs raise an exception.

For each matched functional receiver, `normalized_prs_change` is the mean
member-minus-reference difference over matched finite off-diagonal site-source
pairs. It is dimensionless and uses the ElastNetMT paired calculation. A
positive value means a greater relative mechanical response in the member.
`None` means no finite paired observation. Both site assessments retain the
original selections, projection coverage and model settings. This comparison
supports mechanical hypotheses about state-dependent response. Binding affinity
and the direction of functional modulation require evidence for those endpoints.

## Prioritizing sites for a preferred receptor state

`prioritize_state_selective_sites` compares the same candidate selections
across a preferred receptor state and one or more alternatives. Supply
self-normalized PRS configurations and explicit one-to-one atom maps from
the preferred receptor to the alternatives. Declare the functional region
and control regions on the preferred receptor. The compared PRS populations
and model settings must agree under those maps. The result records the
configuration labels shared by all states and the labels missing in each
state.

For each control, form the normalized functional-minus-control response
within each state. Subtract the alternative contrast from the preferred
contrast. The site score is the smallest difference across matched
configurations, control regions and alternative states. A positive
dimensionless score means the preferred contrast was greater in every
comparison. The per-state profiles retain the original functional and
control responses for interpreting a high or low score.

In the default atom-mapped comparison, sites with missing original atoms or
incomparable modeled sources remain visible and unranked. Partially observed
responses retain available paired comparisons. A rank uses complete finite
comparisons. In this mode, the preferred state's functional assessments retain
the chosen original atom selections for the
[pharmacophore handoff](#generating-pharmacophores-from-an-assessed-site).

```python
from allomt import StateResponses, prioritize_state_selective_sites

priorities = prioritize_state_selective_sites(
    {
        "preferred": StateResponses(preferred_context, preferred_prs),
        "alternative": StateResponses(
            alternative_context, alternative_prs, preferred_to_alternative_atoms
        ),
    },
    preferred_state="preferred",
    sites=preferred_sites,
    functional_atoms=preferred_functional_atoms,
    control_regions=preferred_control_regions,
)
```

The [state comparison example](../../examples/prioritize_site_states.py)
uses the pinned inputs in the [design manifest](../validation/design_panel.json).
Match unique protein atom identities by chain, deposited residue number,
residue name and atom name. Build both elastic networks on the same
mapped Cα population. Use the manifest's functional selection and choose
the geometric controls in the preferred structure before transferring them
to the alternative. Prescreen the preferred structure into contact-connected
distal footprints, then reuse the exact same group and atom correspondences
for every configuration.

The TcTIM replay prefers the 1TCD coordinates and uses the 1SUX
ligand-bound coordinates as the alternative. Its elastic models use the
protein coordinates from each deposition. The pairing exercises sensitivity
to the declared structures and controls for software validation.
[1TCD](https://www.rcsb.org/structure/1TCD) ·
[1SUX](https://www.rcsb.org/structure/1SUX)

The PTP1B replay uses the same preparation convention with 1SUG as the
preferred coordinates and 1T49 as the alternative. Run the example with
`--case ptp1b` to use that pair.
[1SUG](https://www.rcsb.org/structure/1SUG) ·
[1T49](https://www.rcsb.org/structure/1T49)

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/prioritize_site_states.py \
  --structures /path/to/pinned-structures --case tctim \
  --output /path/to/new-state-report.json
```

| Case | Shared Cα nodes | Compared configurations | Ranked footprints | Best minimum contrast |
| --- | ---: | ---: | ---: | ---: |
| TcTIM | 497 | 6 | 22 of 23 | −0.00776 |
| PTP1B | 281 | 6 | 17 of 20 | −0.71225 |

Every unranked footprint lacked a complete atom correspondence in the
alternative structure. Both top-ranked footprints had positive differences
in individual comparisons. Every ranked footprint had a negative minimum
across the declared controls and model settings. The rankings therefore
retain the ordering and show where the specified preferred-state criterion
fails. The TcTIM repeat reproduced the numerical results and coverage.
[Execution receipt](../validation/state_selectivity_execution.json) ·
[Analytic controls](../../tests/test_state_selectivity.py)

### Comparing sites on shared modeled residues

Set `minimum_site_group_coverage` to compare residue-level models on one
common modeled source per retained site group. A group must be present on the
matched source axes in all compared configurations and states. The coverage
denominator is the number of groups in the original preferred site selection.
The same floor applies to all sites. The result records every original group,
the retained preferred groups and their atom indices in each state. A site
with no shared groups or coverage below the floor stays visible and unranked.
The scoring rule and finite-observation requirement are the same as
in the complete atom-mapped comparison.

`StateSelectiveSite.state_atoms` keeps the original preferred site and the
available mapped atoms in each alternative. `missing_preferred_atoms` keeps
all absent atom mappings, including those in retained groups. In projected
mode, the regional assessments use the modeled sources for scoring. For the
[pharmacophore handoff](#generating-pharmacophores-from-an-assessed-site), use
an assessment on the original site atoms in the prepared receptor of interest.

The replay optionally applies a separate floor to the manifest's functional
region. `--minimum-functional-group-coverage` defaults to `1.0`. A lower floor
allows the replay to use the shared functional Cα nodes on both sides and
report the missing groups against the declared reference. The controls are
selected relative to that shared functional region. In the glucokinase pair,
the common axis includes 12 of the 14 declared functional groups and omits
chain A THR168 and LYS169. The comparison uses the 1V4T coordinates as preferred.
[1V4T](https://www.rcsb.org/structure/1V4T) ·
[1V4S](https://www.rcsb.org/structure/1V4S)

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/prioritize_site_states.py \
  --structures /path/to/pinned-structures --case gck \
  --minimum-site-group-coverage 0.8 --minimum-functional-group-coverage 0.8 \
  --output /path/to/new-projected-state-report.json
```

The replay used a site coverage floor of 0.8 in all three cases. TcTIM and
PTP1B used the complete declared functional regions. Glucokinase used the
separate 0.8 functional coverage floor shown above.

| Case | Shared Cα nodes | Compared configurations | Ranked footprints | Positive minimum contrasts |
| --- | ---: | ---: | ---: | ---: |
| TcTIM | 497 | 6 | 23 of 23 | 0 |
| PTP1B | 281 | 6 | 17 of 20 | 0 |
| Glucokinase | 423 | 2 | 36 of 36 | 32 |

The TcTIM projection recovered `POC-10/2` at rank 19 with all of its source
groups represented and one missing alternative atom. The three unranked
PTP1B footprints retained 4 of 8, 6 of 9 and 5 of 8 groups. The projected
scores and individual contrasts for previously ranked TcTIM and PTP1B
footprints reproduced their strict values. The default replay reproduced
both earlier reports byte for byte.

At a site floor of 0.5, PTP1B ranked all 20 footprints. `POC-10/1` entered
at rank 2 on four of its eight groups. Every minimum remained negative.
The ranks depend on the coverage criterion even when the score formula
and functional region are fixed.

The 1V4T model has extra zero modes at the 8 Å and 10 Å cutoffs. Its
glucokinase comparison therefore covers the two mode counts at 12 Å and the
12 retained functional groups. The reported positive minima describe those
two settings.
[Projection execution receipt](../validation/state_projection_execution.json)

### Paired residue controls across states

`prioritize_residue_matched_state_sites` compares the modeled change in
site-to-function response with the change at comparable control residues.
Supply `StateResponses`, the exact modeled functional receivers on the
preferred state, and `FunctionalDistances` to their mapped equivalents in
each state. The method uses one shared modeled source for each retained
site group and checks the coverage against all original site groups.

For each site source, retain control residues whose distance to the nearest
functional receiver is within the declared tolerance in every state. Each
candidate's control pool excludes its original groups and the functional
groups. Controls keep the same identity across states and settings. The
control sets are determined by geometry. Missing or nonfinite PRS for any
used pair leaves the site visible with its controls and without a rank.

For each configuration and alternative state, calculate the preferred-minus-
alternative change in mean normalized PRS over the functional receivers.
Average these changes over the site sources. Subtract the mean of the per-source
medians of paired control changes. The score is the smallest excess across
the compared configurations and alternatives. A positive score means that all
compared excesses were positive. The output records each set of controls, the
actual receiver and source atoms, every contrast, and geometric coverage gaps.
The original preferred atom selection remains available for design handoffs.

The state replay can include both the regional contrast and this paired
residue baseline. Use `--residue-control-tolerance` with a length quantity.
The example reuses the 0.4 nm tolerance and three-controls minimum of the
single-state residue comparison. It applies the tolerance in each receptor
and otherwise uses the same cohort, modeled groups and functional receivers
as the projected regional replay. [Single-state protocol](../validation/residue_matched_protocol.json)

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/prioritize_site_states.py \
  --structures /path/to/pinned-structures --case gck \
  --minimum-site-group-coverage 0.8 --minimum-functional-group-coverage 0.8 \
  --residue-control-tolerance '0.4 nm' \
  --output /path/to/new-paired-controls.json
```

| Case | Compared configurations | Ranked footprints | Positive regional minima | Positive paired minima | Positive in both |
| --- | ---: | ---: | ---: | ---: | ---: |
| TcTIM | 6 | 23 of 23 | 0 | 4 | 0 |
| PTP1B | 6 | 17 of 20 | 0 | 2 | 0 |
| Glucokinase | 2 | 36 of 36 | 32 | 16 | 12 |

The leading paired sites were `POC-16/1` in TcTIM, `POC-13/1` in PTP1B and
`POC-17/1` in glucokinase. The two baselines ask different mechanical
questions. The regional contrast measures response to the same site at
different endpoints. The paired residue contrast holds the endpoint fixed
and compares perturbations of the site with those of control sources. The
glucokinase result still uses the 12 shared functional residues and the two
settings at 12 Å. All three regional reports reproduced their earlier bytes
after removing the new paired analysis field.
[Paired-control execution receipt](../validation/state_residue_controls_execution.json) ·
[Analytic controls](../../tests/test_state_residue_controls.py)

### Shortlists for state-selective design

`prioritize_state_design_sites` runs the regional and paired residue
comparisons on the same PRS results, common site groups and functional
receivers. Define a `StateDesignObjective` for each design question and choose
the score that orders its candidates. The objective can require any
combination of three dimensionless contrasts.

| Score | Requirement expressed by a positive score |
| --- | --- |
| `preferred_regional_contrast` | The site perturbation produces a larger response at the functional region than at every declared control region in the preferred state. |
| `regional_selectivity` | Each matched functional-minus-control contrast is larger in the preferred state than in the alternatives. |
| `residue_selectivity` | Every paired change at the site exceeds the baseline from distance-matched residue controls. |

Each required score must strictly exceed its declared bound. If the objective
names required configurations, every label must be shared by all states.
Retain the observed contrasts when a required setting is unavailable. Each
shortlist records the missing settings and each candidate's unavailable
scores or scores at or below the bound. Competing objectives can be compared
without aggregating their ranks or changing the underlying observations.

```python
from allomt import StateDesignObjective, prioritize_state_design_sites

objective = StateDesignObjective(
    require_above={"regional_selectivity": 0.0, "residue_selectivity": 0.0},
    order_by="residue_selectivity",
    required_configurations=("12 angstrom, 5 modes", "12 angstrom, 10 modes"),
)
design = prioritize_state_design_sites(
    states,
    preferred_state=preferred_state,
    sites=preferred_sites,
    functional_atoms=preferred_functional_atoms,
    control_regions=preferred_control_regions,
    geometry=functional_distances_by_state,
    distance_tolerance="0.4 nm",
    get_value=get_value,
    objectives={"paired preference": objective},
    minimum_site_group_coverage=0.8,
)
selections = design.shortlists["paired preference"].preferred_sites
```

`preferred_sites` contains the ranked selections on the original preferred
receptor, including atoms outside the mechanical model. Pass those selections
and the preferred `ReceptorContext` to `assess_sites` on the selected PRS
configuration before [feature capture](#generating-pharmacophores-from-an-assessed-site).
Use the same prepared receptor for both calls. The analytic handoff verifies
that feature capture receives the original atom selection.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/prioritize_site_states.py \
  --structures /path/to/pinned-structures --case gck \
  --minimum-site-group-coverage 0.8 --minimum-functional-group-coverage 0.8 \
  --residue-control-tolerance '0.4 nm' --design-shortlists \
  --output /path/to/new-state-design-shortlists.json
```

| Case | Positive residue selectivity | Positive by both comparisons | Both and positive preferred contrast | Both with all planned configurations |
| --- | ---: | ---: | ---: | ---: |
| TcTIM | 4 | 0 | 0 | 0 |
| PTP1B | 2 | 0 | 0 | 0 |
| Glucokinase | 16 | 12 | 0 | 0 |

In glucokinase, the 12 joint candidates fell at or below zero on at least one
functional-minus-control comparison in 1V4T. A separate objective required
all six planned configurations and found four unavailable at 8 Å and 10 Å.
The shortlist records these as different reasons for withholding a candidate.
The regional and paired-control results reproduced the previous report bytes
in all three cases.
[Shortlist execution receipt](../validation/state_design_shortlists_execution.json)

### Explaining a state-selective site

Enable `record_source_contrasts=True` in `prioritize_state_design_sites`.
`explain_state_design_site` accepts a shortlisted site or a comparator with
a complete paired residue score. It records the paired site response and
control median per modeled source and comparison. For each residue, leave
its contribution out of the site and control averages and recompute the
minimum across the same settings and alternatives. A positive `score_loss`
means the score falls without that source. The remaining sources retain the
original control sets. For a single-source site the leave-one-out score is
undefined.

Supply `CommunicationModel` results by state and configuration. Use the same
prepared receptors and supply models on mutually mapped residue axes. The
modeled endpoints are the site sources and functional receivers used for
the paired score. Common graph configurations are compared on preferred
atom indices, with their state and model labels retained. Missing graph
configurations are recorded alongside the available evidence.

The route analysis masks the same proposed intermediate on every graph with
a baseline route. It records the leading surviving route or disconnection.
Source omission measures the sensitivity of the reported contrast. A node
mask tests alternative routes on the contact graph at fixed correlations.
Both can motivate specific mechanistic perturbation hypotheses.

```python
import networkx as nx

from allomt import explain_state_design_site

mechanism = explain_state_design_site(
    design,
    site_id="POC-16/1",
    communication_models=models_by_state_and_configuration,
    graph_backend=nx,
    max_paths=3,
    min_abs_correlation=0.2,
)
```

The example calls the public MolSysMT contact and ElastNetMT correlation
operations on the shared Cα models. Use `--explain-site` once per candidate
or comparator. The software check used the leading TcTIM residue-selective
site and the leading glucokinase site for both contrasts. Comparators had a
nonpositive paired score and were chosen by closest modeled group count,
then closest mean distance to the functional region in the preferred state.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/prioritize_site_states.py \
  --structures /path/to/pinned-structures --case tctim \
  --minimum-site-group-coverage 0.8 --residue-control-tolerance '0.4 nm' \
  --design-shortlists --explain-site POC-16/1 --explain-site POC-17/1 \
  --output /path/to/new-site-mechanisms.json
```

| Case and site | Paired score | Largest decrease when one source is omitted | Compared settings with different leading routes |
| --- | ---: | --- | ---: |
| TcTIM `POC-16/1` | 0.01057 | A ASN230, 0.00379 | 5 of 6 |
| TcTIM `POC-17/1` | −0.00246 | A ASN107, 0.00250 | 0 of 6 |
| Glucokinase `POC-3/1` | 0.70201 | A TYR61, 0.08048 | 2 of 2 |
| Glucokinase `POC-16/1` | −0.23273 | A HIS218, 0.02758 | 2 of 2 |

Both leading sites kept a positive paired score under every single-source
omission. In glucokinase `POC-3/1`, masking A VAL207 changed the leading
route in both 1V4T graphs. Masking A PRO59 changed the leading route in both
1V4S graphs. The TcTIM candidate's two masks each rerouted two of the six
graphs in each state. The case replay reproduced the previous numerical
observations and shortlists. The receipt identifies the runtime versions.
[Mechanism execution receipt](../validation/state_mechanism_execution.json) ·
[Analytic control](../../tests/test_state_residue_controls.py)

## Assessing probe-dependent functional modulation

Use `assess_functional_modulation` when a matched assay reports one endpoint in
four conditions at fixed probe and intervention levels. Record the target
construct, readout, ligand identities and levels, and matching assay conditions.
An optional `site_id` links the comparison to a candidate site hypothesis.
Provide provenance for each observation. Probe and pathway matter because the
direction of modulation can vary with both.
[Experimental example of probe dependence](https://pubmed.ncbi.nlm.nih.gov/21989256/)

```python
from allomt import FunctionalAssay, FunctionalReadout, assess_functional_modulation

assay = FunctionalAssay(
    target="reference construct",
    endpoint="normalized signaling response",
    probe="reference probe at level A",
    intervention="candidate at level B",
    conditions="matched analytic control",
    unit="dimensionless",
    site_id="candidate pocket",
)

result = assess_functional_modulation(
    assay,
    basal=FunctionalReadout(1, assay.unit, "control, basal", (0.875, 1.125)),
    probe_only=FunctionalReadout(4, assay.unit, "control, probe", (3.875, 4.125)),
    intervention_only=FunctionalReadout(
        11, assay.unit, "control, intervention", (10.875, 11.125)
    ),
    combined=FunctionalReadout(12, assay.unit, "control, combined", (11.875, 12.125)),
    neutral_margin=0.5,
)
```

The contrast is `(combined - intervention_only) - (probe_only - basal)`. It
measures departure from additivity on the declared endpoint scale. In the
analytic example, the intervention alone changes the baseline by +10. The
probe raises the readout by 3 without the intervention and by 1 with it, so
the modulation is −2 with bounds [−2.5, −1.5]. The result is `decreased`.
For a probe that lowers the endpoint, an upward shift can mean weaker
suppression. Establish the physiological meaning of the readout before
interpreting the contrast as activation or inhibition.

Supply values already expressed on the same additive scale and in the exact
assay unit. For physical units, use the shared PyUnitWizard conversion at
acquisition and extract in the explicit assay unit. Bounds and `neutral_margin`
use that same unit. The margin is the caller's smallest meaningful change for
this comparison. The result retains the original unit and records of all four
conditions.

The operation propagates bounds through subtraction. Interpret the output
range under the caller's joint coverage of the four inputs. The direction is
`increased` or `decreased` when the whole range lies strictly above or below
the neutrality band. `within_margin` requires the entire range to lie inside
the band. An overlapping range or a point estimate alone yields `unresolved`.
Use `None` for an unavailable condition. The tool returns `missing_conditions`
and preserves any partial contrasts supported by the inputs. This comparison
describes an assay-level interaction at the recorded levels. A molecular
mechanism and prediction at other levels require evidence for those questions.
The analytic controls also checked explicit rate-unit intake under an alternate
PyUnitWizard session policy.
[Analytic controls](../../tests/test_functional_modulation.py)

### Assessing a measured concentration series

`assess_functional_dose_profile` applies the four-condition comparison to
specified probe and intervention concentration pairs in one assay. Each
`FunctionalDoseReadout` holds a readout or a summary for one measured pair.
Record ligand identities in the assay along with the shared conditions and
normalization. Declare one concentration unit for both axes. At acquisition,
use PyUnitWizard to extract physical quantities in that unit and use the
recorded concentration values as the keys. Zero marks the absence of a ligand.

```python
from allomt import (
    FunctionalAssay,
    FunctionalDoseReadout,
    FunctionalReadout,
    assess_functional_dose_profile,
)

assay = FunctionalAssay(
    "reference construct",
    "normalized signaling response",
    "probe",
    "modulator",
    "one assay with a shared calibrator",
    "% of calibrator",
    "candidate site",
)
observations = [
    FunctionalDoseReadout(
        probe, intervention, FunctionalReadout(value, assay.unit, record)
    )
    for probe, intervention, value, record in (
        (0, 0, 1, "buffer"),
        (1, 0, 4, "probe"),
        (0, 100, 11, "modulator"),
        (1, 100, 17, "combination"),
    )
]
profile = assess_functional_dose_profile(
    assay,
    observations=observations,
    dose_pairs=[(1, 100), (1, 1000)],
    concentration_unit="nM",
    neutral_margin=0.5,
)
```

The first comparison returns a +3 point contrast with unresolved direction.
The second retains the probe-only effect and identifies `intervention_only`
and `combined` as missing. Duplicate observations and inconsistent endpoint
units are rejected. Each result retains its original readouts and declares
the exact fixed concentrations on its assay. This lets the same result be
used in a mutation comparison at matched concentrations and a shared
normalization across constructs.
[Profile and mutation composition tests](../../tests/test_functional_dose_profile.py)

#### Published M4 concentration series

The versioned protocol uses the TruPath measurements at 0.1, 1 and 10 nM
iperoxo and 0.1, 1 and 10 µM LY2033298. It fixes the four-condition
comparisons and the 16 source means, counting the shared controls once. The
recipe uses SciPy to create a nominal 95% simultaneous interval family by
applying Bonferroni to two-sided Student t intervals for the means. Marginal
intervals assume approximately normal experiment-level responses and use the
published SEM and independent experiment count. The Bonferroni step allows
dependence between cells. AlloMT propagates the resulting joint bounds to the
contrasts and applies the declared five-point margin for this software
check. [Study](https://doi.org/10.7554/eLife.83477) ·
[Protocol](../validation/m4_functional_dose_protocol.json) ·
[Bonferroni method](https://www.itl.nist.gov/div898/handbook/prc/section4/prc473.htm) ·
[SciPy t distribution](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.t.html)

| Iperoxo (nM) | 0.1 µM LY2033298 | 1 µM LY2033298 | 10 µM LY2033298 |
| ---: | ---: | ---: | ---: |
| 0.1 | +7.97 | −6.42 | −20.70 |
| 1 | +6.85 | −15.09 | −43.09 |
| 10 | −7.15 | −43.52 | −76.29 |

The table gives point contrasts in percentage points of the iperoxo maximum.
All nine comparisons had unresolved direction with the chosen bounds and
margin. The 1 nM and 1 µM pair reproduced the independent fixed-dose result.
Removing the 1 µM modulator-only observation withheld only the three
contrasts at that concentration and retained their probe-only effects.
The mutation comparison on a shared scale is covered by an analytic test.
The published pERK1/2 variant comparison still requires common normalization.

With SciPy available, replay the versioned measurements outside the
checkout. The command reads the transcribed summaries and writes a new JSON
report with the bounds, the missing-control outcomes and runtime origins.

```bash
python /path/to/allomt/examples/replay_m4_dose_profile.py m4_doses.json
```

The receipt records the wheel built from `dadaa9c`, installed in a replay
environment that inherited SciPy from the isolated MVP profile. Two installed
runs produced identical reports. The same wheel also reproduced the original
M4 assay, normalization control and structural results.
[Replay script](../../examples/replay_m4_dose_profile.py) ·
[Installed replay receipt](../validation/m4_functional_dose_execution.json)

### Selecting candidates against a functional objective

`select_functional_candidates` evaluates several measured dose profiles under
one declared objective. The objective identifies the target, probe, endpoint,
assay conditions including the normalization, and both units. Each criterion
specifies an inclusive minimum, maximum or range at an exact concentration
pair. A modulation criterion uses the four observations. An
`intervention_effect` criterion uses the basal and intervention-only
observations and remains available when the combined observation is missing.

```python
from allomt import (
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    select_functional_candidates,
)

objective = FunctionalDesignObjective(
    target=profile_a.assay.target,
    endpoint=profile_a.assay.endpoint,
    probe=profile_a.assay.probe,
    conditions=profile_a.assay.conditions,
    unit=profile_a.assay.unit,
    concentration_unit="nM",
    criteria=(
        FunctionalDesignCriterion("modulation", 1, 100, minimum=5),
        FunctionalDesignCriterion("intervention_effect", 1, 100, maximum=10),
    ),
)
selection = select_functional_candidates(
    {"candidate A": profile_a, "candidate B": profile_b},
    objective=objective,
)
```

An interval wholly within the required range meets the criterion. An interval
disjoint from that range fails it. A partially overlapping interval, missing
pair, missing observation or absent bound leaves the criterion unresolved
with its reason. All criteria must meet their ranges to select the candidate.
A definite failure of any criterion fails the objective. The result retains
each criterion even when the overall outcome is established. Use jointly
enclosing bounds for simultaneous inference across the evaluated criteria
and candidates.

Each decision carries the candidate assay and site ID. The criterion result
retains the contributing dose comparison and its observations, with units
and provenance. Use that site identity to link mechanical evidence and
prepared receptor selections for PharmacophoreMT and BindingMT operations.
Analytic tests cover all three outcomes, incompatible assay input, equality
at a threshold and a missing combined observation with a supported direct
effect. [Selection tests](../../tests/test_functional_design.py)

#### M4 candidate selection replay

Use the published human M4 TruPath assay at 1 nM iperoxo and 0.1 and 1 µM
LY2033298 or VU0467154. At both concentrations, the illustrative objective
requires modulation of at least +5 points and modulator-only activation of
at most +10 points on the normalized endpoint. The source supplies separate
controls for each intervention. The protocol records 12 observed means and
their SEMs and experiment counts. The example targets nominal 95%
simultaneous coverage by allocating the five-percent error across the two
tables and then across the means in each table. The marginal Student t intervals
assume approximately normal experiment-level observations.
[Study](https://doi.org/10.7554/eLife.83477) ·
[Candidate protocol](../validation/m4_functional_design_protocol.json) ·
[Bonferroni method](https://www.itl.nist.gov/div898/handbook/prc/section4/prc473.htm)

| Intervention | Dose (µM) | Modulation and interval | Modulator-only activation and interval |
| --- | ---: | ---: | ---: |
| LY2033298 | 0.1 | +6.85 [−81.32, 95.02] | +19.96 [−37.42, 77.34] |
| LY2033298 | 1 | −15.09 [−133.00, 102.83] | +59.20 [−16.63, 135.03] |
| VU0467154 | 0.1 | −2.82 [−114.14, 108.51] | +6.04 [−31.01, 43.09] |
| VU0467154 | 1 | −5.42 [−128.92, 118.08] | +14.74 [−30.04, 59.52] |

The table gives percentage points of the iperoxo maximum. Each interval
crosses the corresponding illustrative threshold. Both candidates remain
unresolved and the selection is empty. The report also links each decision
to the modulator footprint in its own co-bound structure. Pairwise analysis
with 7TRK used 267 shared Cα atoms for 7TRP and 271 for 7TRQ. Both pairs
retained communication routes at 8 Å and zero routes at 10 Å under the
declared correlation threshold. [7TRK](https://www.rcsb.org/structure/7TRK) ·
[7TRP](https://www.rcsb.org/structure/7TRP) ·
[7TRQ](https://www.rcsb.org/structure/7TRQ)

Use the [isolated installed profile](#isolated-installed-mvp-replay) with
SciPy, MolSysMT, ElastNetMT and NetworkX. Place the three mmCIF files named in
the protocol in `structures/`. The command checks the structure hashes and
generates both decisions with their assay and route evidence in one report.

```bash
python /path/to/allomt/examples/replay_m4_functional_design.py structures m4_candidates.json
```

The wheel built from `e6f47d9` reproduced this report byte for byte in two
installed runs. The receipt identifies the protocol and records the criterion
values, structural mapping and the rejection of a modified mmCIF. The same
installation verified all three analytic outcomes and reproduced the earlier
measured dose profile.
[Replay script](../../examples/replay_m4_functional_design.py) ·
[Installed selection receipt](../validation/m4_functional_design_execution.json)

### Selecting candidates across functional contexts

`select_functional_candidates_across_contexts` receives a candidate's dose
profiles by named context. A `FunctionalContext` wraps that context's
functional objective. The same candidate uses the same intervention identity
throughout. The assay conditions, dose pairs, endpoint and unit follow each
context's objective. With only context requirements, different assay scales
are supported. For example, require increased modulation in a preferred
condition and a small absolute effect in the comparison condition.

An optional `FunctionalSelectivityCriterion` constrains preferred modulation
minus comparison modulation. Declare each probe concentration and a shared
intervention concentration. Both objectives must use the same concentration
unit, endpoint and response unit. Supply the same `normalization_id` in both
contexts only when their measurement scale has a common calibration. The
signed difference and its interval come from the two matched contrasts.
Interval subtraction is conservative with joint bounds, including when
observations are shared.

```python
from allomt import (
    FunctionalContext,
    FunctionalSelectivityCriterion,
    select_functional_candidates_across_contexts,
)

selection = select_functional_candidates_across_contexts(
    {
        "candidate A": {
            "preferred": measured_preferred_profile,
            "comparison": measured_comparison_profile,
        }
    },
    contexts={
        "preferred": FunctionalContext(preferred_objective, "shared calibration"),
        "comparison": FunctionalContext(comparison_objective, "shared calibration"),
    },
    selectivity_criteria=(
        FunctionalSelectivityCriterion(
            "preferred", "comparison", 1, 10, 100, minimum=8
        ),
    ),
)
```

All required context criteria and quantitative contrasts must meet their
ranges before a candidate is selected. A definite failure still applies if
another context is missing. Unknown context labels and inconsistent
intervention identities are rejected. The report retains each context
decision and both contributing dose comparisons for a requested contrast.
Analytic tests show selection, failure from poor selectivity despite meeting
both context objectives, and unresolved comparisons because of a missing
context, dose pair, readout or bound.
[Functional selectivity tests](../../tests/test_functional_selectivity.py)

#### M4 probe selectivity replay

Keep the published 1 nM iperoxo assay and its previous criteria at 0.1 and
1 µM modulator. For 100 nM acetylcholine, require a modulation interval
within ±5 points of its own endpoint scale at the same modulator levels.
These thresholds are illustrative. The two probe tables are normalized
to their respective agonist maxima. Apply the criteria within each scale
and reject a request to subtract the two modulations. The two-context
protocol pins the prior iperoxo inputs and sites and adds the acetylcholine
means, SEMs and experiment counts from the same study. The example targets
nominal 95% simultaneous coverage by allocating the five-percent error
across the two probes, then the candidate tables, then the means in each
table. [Study](https://doi.org/10.7554/eLife.83477) ·
[Selectivity protocol](../validation/m4_functional_selectivity_protocol.json)

| Intervention | Dose (µM) | Acetylcholine modulation and interval |
| --- | ---: | ---: |
| LY2033298 | 0.1 | −15.35 [−284.61, 253.91] |
| LY2033298 | 1 | −32.51 [−228.22, 163.20] |
| VU0467154 | 0.1 | −6.96 [−95.97, 82.05] |
| VU0467154 | 1 | +2.03 [−130.32, 134.38] |

Values are percentage points of the acetylcholine maximum. The two
candidate decisions were unresolved with the declared bounds, including
all 12 criteria across the two probes. The report links the existing
structural evidence to the iperoxo context using the pinned receipt.
The stored protocol lets the replay run in the
[installed profile](#isolated-installed-mvp-replay) without acquiring the
workbook or repeating the structural calculations.

```bash
python /path/to/allomt/examples/replay_m4_functional_selectivity.py m4_selectivity.json
```

The wheel from `1ec27a0` reproduced the report byte for byte in two installed
runs. The receipt records the 24 checked means, the 12 verified criteria,
the shared-calibration controls and rejection of a modified linked receipt.
The same wheel reproduced the prior single-context candidate decisions.
[Replay script](../../examples/replay_m4_functional_selectivity.py) ·
[Installed selectivity receipt](../validation/m4_functional_selectivity_execution.json)

### Assessing paired functional effects by experiment

Use `assess_paired_functional_modulation` with `FunctionalExperiment`
records for one fixed-dose assay, or
`assess_paired_functional_dose_profile` with dose readouts grouped by
independent experiment ID. The same assay unit applies to all readings.
Multiple point readings within an arm are technical replicates. AlloMT
averages them before forming each contrast. Each contributing experiment
then has equal weight regardless of its number of technical readings.

```python
from allomt import FunctionalDesignCriterion, assess_paired_functional_dose_profile

profile = assess_paired_functional_dose_profile(
    assay,
    experiments=readings_by_experiment,
    dose_pairs=((100, 1000),),
    concentration_unit="nM",
    neutral_margin=20,
    estimate_bounds=experiment_interval,
)
reduction = FunctionalDesignCriterion(
    "intervention_at_fixed_probe", 100, 1000, maximum=-20
)
```

The `intervention_at_fixed_probe` effect uses combined minus probe-only
within each experiment. The net `modulation` contrast further subtracts
intervention-only minus basal and requires all four arms. The paired
profile can supply either effect to functional selection. Every effect
reports its contributing experiment values and the missing arms of excluded
experiments. An arm absent throughout is distinguished from arms observed
in different experiments with no usable pairing.

The supplied interval estimator receives the effect name and the ordered
values from contributing independent experiments. It is called when at
least two experiments contribute and may return an enclosing interval or
`None`. The caller determines the uncertainty method and the joint
coverage needed across criteria and contexts. Tests cover unequal numbers
of technical readings, incomplete arms, distinct dose pairs and arms with
no matching experiment.
[Paired effect tests](../../tests/test_functional_replicates.py)

#### Independent NTSR1 mini-G replay

The replay uses the human NTSR1 Figure 3A recruitment data at 100 nM
neurotensin and 1 µM SBI-553. Use the annotated dose coordinate on each
arm's own row. The workbook places vehicle controls on rows 16 and 14 for
mini-Gq and mini-Go while the combinations appear on rows 6 and 4. The
protocol preserves the 63 selected source cells and groups them by their
experiment labels. Each block uses its vehicle mean as zero and its own
vehicle-to-neurotensin response as 100. [Publication](https://doi.org/10.1038/s41586-025-09643-2) ·
[Deposited workbook](https://doi.org/10.7910/DVN/J10DSJ) ·
[Replay protocol](../validation/ntsr1_paired_functional_protocol.json)

The illustrative objective requires a reduction of at least 20 percentage
points in mini-Gq and a change within ±20 points in mini-Go. The intervals
are computed on the independent block effects using Student t with a
Bonferroni allocation over the two criteria. The nominal 95% joint
coverage assumes approximately normal block-level effects.

| Context | Source experiment blocks | Effect at fixed neurotensin and interval (points) | Criterion |
| --- | ---: | ---: | --- |
| mini-Gq | 3 | −89.20 [−91.98, −86.43] | Meets reduction requirement |
| mini-Go | 4 | −21.25 [−55.74, 13.25] | Unresolved |

The mini-Gq reduction meets its requirement. The mini-Go interval crosses
the tolerance boundary, leaving the joint decision unresolved. Both mini-G
contexts lack paired modulator-only measurements, so their net-modulation
effects remain unavailable. A four-arm analytic control retains a +9
unit change at fixed probe and a +6 unit net contrast after subtracting
the intervention-only effect. It reproduces both effects despite different
baselines across the three blocks.

With SciPy available, the following command uses the transcribed protocol
to generate the experimental and analytic reports together.

```bash
python /path/to/allomt/examples/replay_ntsr1_paired_functional.py ntsr1_paired.json
```

The wheel from `ca7867d` reproduced the report byte for byte in two installed
runs. The receipt records verification against the source workbook,
within-experiment effects and bounds, the four-arm control and the earlier
M4 context replay.
[Replay script](../../examples/replay_ntsr1_paired_functional.py) ·
[Installed paired replay receipt](../validation/ntsr1_paired_functional_execution.json)

### Replaying an M4 site, deposited pose and functional decision

The replay follows `LY2033298` and `m4-extracellular-ly2033298-site` from the
deposited 7TRP placement to a functional decision. The structural input is the
engineered M4 complex. The functional input comes from the published wild-type
M4, iperoxo and Gαi1 TruPath assay. The recipe reuses the two-candidate
functional protocol and its simultaneous 95% interval family.
[M4 study](https://doi.org/10.7554/eLife.83477) ·
[7TRP structure](https://www.rcsb.org/structure/7TRP) ·
[IUE component](https://www.rcsb.org/ligand/IUE)

The structural recipe maps the 7TRP IUE heavy-atom contacts and the 7TRK
Gαi1 interface at 4 Å. The receptor preparation preserves two observed M4
segments and the two deposited disulfides. MolSysMT uses PDBFixer for missing
heavy-atom coordinates, completes the segment termini and assigns the declared
peptide template states. The segment termini are modeled preparation choices.
The ligand atom names map exhaustively to the pinned CCD chemistry. The
recipe checks the identities and coordinates of the observed receptor and
ligand atoms after H5MSM readback. Only observed site atoms enter the feature
selection. The GNM uses the shared Cα positions and a 10 Å cutoff.
[Input and preparation protocol](../validation/m4_design_handoff_protocol.json)

Use the installed AlloMT package with MolSysMT, ElastNetMT, PharmacophoreMT,
PyUnitWizard and the example dependencies, including OpenMM, PDBFixer, RDKit,
TopoMT, NetworkX and SciPy. Place the pinned `7TRK.cif`, `7TRP.cif` and `IUE.cif`
in the same directory as the pinned `1TCD.pdb` and `1SUX.pdb` control inputs.
Run from outside the AlloMT checkout and choose a new output directory.
[BTS input manifest](../validation/design_panel.json)

```bash
python /path/to/allomt/examples/replay_m4_design_handoff.py \
  --structures /path/to/inputs --output /path/to/m4-handoff
```

`handoff.json` includes the source and site mappings, PRS and DCI, native
hypothesis and pose identities, matching criteria, and the functional
decision. The prepared structures and native hypotheses are written beside
it. The ligand evaluation uses the reopened hypotheses in the deposited
coordinate frame. The `bts-control/` output retains the mapped 1TCD site
handoff, including four reopened hypotheses and the incomplete-connectivity
diagnostic on the deposited 1TCD input.

The observed M4 footprint covers nine residues and maps to 17 Gαi1 interface
receivers through a 267-node receptor model. PharmacophoreMT recognizes six
aromatic receptor features. The declared profile makes each projected feature
essential and requires a one-to-one assignment. The ligand carries two
recognized aromatic rings, and the deposited pose returns `not_matched`
throughout the 64-hypothesis enumeration. That result describes this
aromatic-only profile. The four measured functional criteria remain
`unresolved` at 1 nM iperoxo and 100 or 1,000 nM LY2033298, so the workflow
abstains under the declared functional objective.

Two runs with the installed AlloMT and provider wheels reproduced the native
hypotheses, pose evaluations and functional decision. The H5MSM artifact
hashes were specific to each run. The execution record contains the installed
versions, input hashes, and results of the BTS and changed-CCD controls.
[Replay script](../../examples/replay_m4_design_handoff.py) ·
[Installed handoff receipt](../validation/m4_design_handoff_execution.json)

### Comparing assayed variants and their double mutant

Wrap each `assess_functional_modulation` result in a `FunctionalVariant`.
Use the same declared reference construct, readout scale, probe and
intervention levels, assay conditions, units and site ID. Each measured
construct has its own `FunctionalAssay.target`. A variant records its exact
substitutions relative to the reference by chain, residue ID, original name
and replacement name. Supply a common normalization across constructs.

`compare_mutation_modulation` reports variant minus reference for the signed
modulation, basal readout and probe effect without intervention. The caller
declares one neutral margin in the assay unit and may choose an increase or
decrease of the signed modulation as the goal. Each interval is propagated
from the jointly covered observations. Incomplete assays retain available
basal and probe contrasts. A point estimate without bounds has unresolved
direction. The basal and probe contrasts give functional context for the
modulation comparison.

```python
from allomt import (
    FunctionalVariant,
    ResidueIdentity,
    ResidueSubstitution,
    compare_mutation_modulation,
)

substitution = ResidueSubstitution(ResidueIdentity("A", "10A", "SER"), "ALA")
reference = FunctionalVariant("reference construct", reference_profile)
variant = FunctionalVariant("reference construct", variant_profile, (substitution,))
comparison = compare_mutation_modulation(
    reference, variant, neutral_margin=0.5, desired_change="increase"
)
```

For `assess_mutation_epistasis`, supply two single mutants at distinct
positions and their exact double, all on the same reference. If `M` denotes
the modulation contrast, the additive expectation is `M_A + M_B - M_ref`
and epistasis is `M_AB - M_A - M_B + M_ref`. Each construct contributes
once to the epistasis bounds. The result includes the observed changes
from either single to the double and each variant's comparison with the
reference, so a compensating effect can be interpreted on the measured scale.

Use `map_mutation_hypothesis` to connect a site mechanism to a declared
assay reference and its numbering scheme. Supply a mapping from preferred
receptor group indices to `ResidueIdentity` records. The output identifies
modeled site sources and tested route intermediates, preserves the prepared
receptor and site provenance, and lists groups with unavailable residue
labels. Pass it as `hypothesis` to either comparison to link substitutions
by exact construct, site, chain, residue ID and reference residue name.
Substitutions outside the mapped hypothesis remain visible.

The analytic control reproduced modulation of +4 in the reference, 0 in
the first single, +3 in the second single and +4 in the double. The first
single retained basal activity and the probe effect within the declared
margin. The additive expectation was −1 and the epistasis contrast was +5
with bounds [4.5, 5.5]. With the combined condition unavailable for the double,
the additive expectation remained available and the epistasis contrast was
unavailable.

The TcTIM and glucokinase replays exercise the structural trace through the
`mutation_hypotheses` field added by `--explain-site`. It labels the modeled
site residues and tested intermediates in the deposited numbering scheme.
The analytic controls cover the matched comparison and exact double mutant.
[Analytic controls](../../tests/test_functional_mutation.py) ·
[Execution receipt](../validation/functional_mutation_execution.json)

### Independent M4 functional replay

Replay the human wild-type M4 TruPath Gαi1 assay at 1 nM iperoxo and 1 µM
LY2033298. The fixed inputs come from Figure 1 supplement 1B of Vuckovic, Wang,
Pham et al. The protocol records the normalization, cell system, source workbook
hash, sheet and cells, and the published means, SEMs and experiment counts.
The margin is zero for this software check. [Publication](https://doi.org/10.7554/eLife.83477) ·
[Protocol](../validation/m4_functional_protocol.json)

| Condition | Mean (% of iperoxo maximum) | SEM | Experiments |
| --- | ---: | ---: | ---: |
| Buffer | −12.26 | 3.75 | 4 |
| Iperoxo | 49.59 | 3.06 | 4 |
| LY2033298 | 46.94 | 5.80 | 4 |
| Both | 93.71 | 2.25 | 4 |

The signed iperoxo effect was +61.85 percentage points above buffer and +46.76
above the modulator-only baseline. AlloMT returned a contrast of −15.09 points
and direction `unresolved` because the published means and SEMs supply no joint
bounds. The contrast describes the change in incremental response at the
declared doses. The paper's fitted cooperativity describes the concentration
series. Removing the modulator-only arm preserved the +61.85 point probe effect
and returned `missing_conditions` for modulation.
[Assay source data](https://cdn.elifesciences.org/articles/83477/elife-83477-fig1-figsupp1-data1-v1.xlsx)

In the pERK1/2 control at the same doses, the wild-type panel uses percent of
the 10% FBS response and the T433R panel uses percent of the iperoxo maximum.
`compare_mutation_modulation` rejected the difference in scale. The protocol
retains both cell mappings and the T433R identity so the comparison can be
revisited when measurements share a normalization.
[Wild-type pERK panel](https://cdn.elifesciences.org/articles/83477/elife-83477-fig1-figsupp2-v1.jpg) ·
[Variant pERK panel](https://cdn.elifesciences.org/articles/83477/elife-83477-fig7-figsupp2-v1.jpg)

The same allosteric site ID connects the assay and the structural evidence.
MolSysMT provides nine receptor residues within 4 Å of deposited LY2033298
in 7TRP and 17 receptor residues within 4 Å of Gαi1 in 7TRK. All 26 residues
mapped to Cα atoms shared across the two structures. Both GNM settings used
the same 267 receptor Cα atoms. The receiver-mean normalized PRS for 7TRK and
7TRP was 0.01515 and 0.01417 at 8 Å, and 0.00985 and 0.00930 at 10 Å.
The graphs retained different leading routes at 8 Å and zero routes in either
structure at 10 Å under the same minimum absolute correlation of 0.2. The
coordinates come from engineered complexes and the models use an isolated
receptor boundary. PRS values and graph routes describe model behavior on those
coordinates, while the assay measures signaling in wild-type human M4 cells.
[Iperoxo-bound 7TRK](https://www.rcsb.org/structure/7TRK) ·
[Co-bound 7TRP](https://www.rcsb.org/structure/7TRP)

Run the replay from the [isolated installed MVP profile](#isolated-installed-mvp-replay).
Download the two mmCIF files from the protocol into `structures/`. The script
checks their SHA-256 hashes before parsing and uses the transcribed assay values
locally. The output records separate functional and structural evidence with
the protocol and example hashes, coverage, excluded route steps and runtime
import origins. The recorded execution used the existing AlloMT wheel from
`ff02c94` and the example from this checkout.

```bash
python /path/to/allomt/examples/replay_m4_functional.py structures m4_evidence.json
```

[Replay script](../../examples/replay_m4_functional.py) ·
[Execution receipt](../validation/m4_functional_execution.json)

## Comparing a site perturbation with structural motion

Use `compare_site_motion` to ask whether the movement predicted after a
specified force at a candidate site points in the same direction as a
structural change at a declared functional region. Supply live or reopened
ElastNetMT `ForceResponseSamples`. The force source atoms must fall on the
declared site or its modeled groups. The force response uses the model's
original Cartesian axes. Directional PRS comparisons to structural changes
provide the motivation for this analysis.
[Atilgan et al. (2010)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2913187/)

Align the observed structure to the force model's reference structure using
declared anchors, for example with MolSysMT `least_rmsd_fit`. Subtract reference
coordinates from aligned observed coordinates for the explicitly matched
atoms. Pass the displacements as a length quantity in `observed_atoms` order.
Use original reference indices for the site and functional selections and
original observed indices for the displacement rows. `atom_map` links the
two index spaces. The caller determines the correspondence and alignment.

```python
from elastnetmt import ForceResponseSamples
from pyunitwizard import get_value

from allomt import compare_site_motion

motion = compare_site_motion(
    ForceResponseSamples.load(force_archive),
    reference_receptor=reference_context,
    observed_receptor=observed_context,
    site_id="candidate site",
    site_atoms=site_atoms,
    functional_atoms=functional_atoms,
    atom_map=reference_to_observed_atoms,
    observed_atoms=observed_atom_order,
    observed_displacements=aligned_deltas,
    alignment=alignment_description,
    get_value=get_value,
)
```

The signed cosine ranges from −1 for opposite directions to +1 for matching
directions. The regional value compares the concatenated vectors on matched
atoms, so atoms with larger vector magnitudes contribute more. Each matched
receiver also has its own cosine. A zero-length vector leaves its cosine
undefined, and an empty match leaves the regional cosine undefined. The result
identifies unmodeled functional atoms and modeled atoms without observations,
using reference indices. It retains both receptor contexts and the force
sources, vectors, model settings and attribution. Use a distal functional
selection when testing communication away from the force sources. Structural
agreement supports a directional hypothesis for this force and alignment.
Functional effect and causal pathway require their own evidence.

The source integration reopened a directional response archive generated on a
four-atom geometric control with ElastNetMT `8361603` and MolSysMT `a8bf1f17a`.
Aligned control motions in both directions gave cosines of −1 and +1 with a
permuted atom map and angstrom inputs under an alternate unit policy.
[Directional comparison tests](../../tests/test_site_motion.py)

## Comparing communication routes and perturbations

Use `compare_communication_routes` to ask which sequences of contacting
residues connect a candidate site to a functional region in the supplied
models. Use MolSysMT `get_contacts` for original atom-index contact pairs
and ElastNetMT `get_cross_correlations` for normalized correlations, or
prepare compatible inputs from another provider. Supply one representative
atom per residue group and record the contact criterion, correlation estimator
and model settings in the configuration provenance.

```python
import networkx as nx

from allomt import CommunicationModel, compare_communication_routes

analysis = compare_communication_routes(
    {
        "reference model": CommunicationModel(
            receptor, node_atoms, contact_pairs, correlations, model_provenance
        ),
        "comparison model": CommunicationModel(
            member_receptor,
            member_nodes,
            member_contacts,
            member_correlations,
            member_provenance,
            reference_atoms=reference_atoms_in_member_node_order,
        ),
    },
    reference=receptor,
    site_id=site_id,
    site_atoms=site_atoms,
    functional_atoms=functional_atoms,
    graph_backend=nx,
    max_paths=5,
    min_abs_correlation=0.2,
)
```

Each correlation matrix follows its model's atom order. For separately
prepared structures, `reference_atoms` gives the reference counterpart of
each model node in that same order. All models must cover the same mapped
reference nodes. Site and functional selections retain original reference
indices and project by exact atom identity or residue group. Unmapped atoms
remain visible. The projected regions must be disjoint.

A contact with nonzero absolute correlation at or above the threshold has
dimensionless cost `-log(abs(correlation))`. Both signs are retained in the
step evidence. The caller supplies NetworkX for the bounded loopless path
search. AlloMT retains up to `max_paths` paths per model, using site and
functional nodes as endpoints only. It evaluates the union of these paths
across all models. A path can remain supported outside the retained ranks.
Per-step evidence distinguishes missing contacts, undefined correlations and
correlations excluded by the threshold. The summary orders routes by support
count, retained-rank count, then median cost. This use of contact-filtered
correlations and alternative paths follows dynamical network analysis.
[Van Wart et al. (2014)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3958135/) ·
[NetworkX path search](https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.simple_paths.shortest_simple_paths.html)

For the first comparable pair with a route-specific interior residue, AlloMT
masks one exclusive node per available branch and recalculates the leading
route and cost in configurations where both alternatives were supported.
Graph masking tests dependence on the chosen contacts and correlations. For a
follow-up comparison, prepare a perturbation at the nominated group and a
matched control, keep the same mapped regions, and recompute the contact and
response inputs. The regional PRS or aligned structural motion can serve as
a predefined readout for a change in model response. A causal molecular route
or a signed functional effect requires independent evidence. An empty path
list records disconnection on the supplied graph, including cases without
mapped endpoints.

The [branched test](../../tests/test_communication.py) checks two known routes,
ranking reversal, atom reordering, coverage, and rerouting after reciprocal
masking. The [runnable 1TCD example](../../examples/compare_communication_routes.py)
uses the saved pocket selections, MolSysMT contacts and an ElastNetMT ANM
over two cutoffs and mode windows. It uses separate receiver selections as
software controls. Provide NetworkX in the caller's development environment
to run the example and graph tests.

```bash
python examples/compare_communication_routes.py /path/to/report.json --site POC-16 --chain A
```

The 1TCD replay used MolSysMT `a8bf1f17a`, ElastNetMT `8361603` and NetworkX
`3.7`. The 8 and 10 Å contact networks and 5 and 10 mode windows yielded eight
distinct paths in the union of their first three paths. All eight were eligible
across all four graphs. Masking original molecule-wide group index `189`
changed the leading path in the 10 Å graphs and preserved it in the 8 Å graphs.

### Measuring route support in ensembles

Use `compare_ensemble_routes` to measure whether the contacts of existing
allosteric routes coexist in individual conformations. Supply ordered paths
on the original reference atom axis, such as `route.atoms` from a communication
analysis. Each node represents a distinct residue group. Supply each cohort's
prepared context, native node axis and explicit reference correspondence for
a different context. All cohorts use the same declared contact definition.

Each `RouteContactFrame` retains its original structure index, undirected
contact pairs and supplied nonnegative weight. `observed_atoms=None` means
the full native node axis was observed. Use an explicit subset for partial
observations or an empty tuple for an unavailable frame. A route contributes
to observed coverage when all its nodes are available and counts as supported
when every consecutive contact is present in that frame. Edge marginals and
per-node coverage show where observations are missing or contacts alternate.

The reported support among observed frames is the supporting weight divided
by the observed weight. Full-cohort bounds assign the unobserved weight first
to absent routes and then to supported routes. Bounds describe the effect of
missing coverage in the declared sample. Relative to a named baseline, the
direction of change follows the bounds on the difference. Frame assignments
and weights are inputs. This operation summarizes contact evidence for fixed
route hypotheses. [Provider responsibilities](../COMPONENT_RESPONSIBILITIES.md)

```python
from allomt import compare_ensemble_routes

support = compare_ensemble_routes(
    {"condition A": contacts_a, "condition B": contacts_b},
    reference=reference_context,
    routes={"first route": first_route.atoms, "second route": second_route.atoms},
    baseline="condition A",
)
```

The analytic control gives each of two consecutive contacts 50% marginal
support and gives the complete route 0% support because the contacts alternate.
It also exercises unequal frame weights, reordered atoms and missing residues.
[Analytic controls](../../tests/test_ensemble_routes.py)

The [runnable example](../../examples/compare_ensemble_routes.py) reads the
packaged villin topology from H5MSM and its 20 conformations from DCD using
MolSysMT. It compares two fixed routes from chain A ASP44 to PHE51 at a 0.8 nm
Cα cutoff. Each half has ten equally weighted frames and full route coverage.
The two routes were selected as software controls for opposite changes.

| Villin route | First ten frames | Last ten frames |
| --- | ---: | ---: |
| Via A LYS48 | 9 of 10 | 6 of 10 |
| Via A THR54 | 0 of 10 | 3 of 10 |

For TcTIM, use a report from the [state mechanism replay](#explaining-a-state-selective-site).
The example reads both leading routes for `POC-16/1` at 8 Å and five modes,
checks the deposited residue labels under the saved atom correspondence and
measures their contacts in 1TCD and 1SUX. Both fixed routes had all contacts
present in both deposited structures under this cutoff.

```bash
python examples/compare_ensemble_routes.py --case villin --output /path/to/new-villin.json
python examples/compare_ensemble_routes.py --case tctim \
  --structures /path/to/pinned-structures --mechanism-report /path/to/state-mechanisms.json \
  --output /path/to/new-tctim.json
```

[Ensemble route execution receipt](../validation/ensemble_route_execution.json)

### Testing coexistence and redundancy among routes

Pass `route_families` to `compare_ensemble_routes` to evaluate alternatives
between identical ordered endpoints. Each `RouteFamily` names distinct
paths already supplied in `routes` and can nominate intermediate atoms
on the reference axis. Each frame contributes to a family's analysis when
all nodes in that family are observed. The result records the exact sets of
supported routes with their original frame indices, including frames without
a route. It also reports weighted availability of any route, exactly one
route or multiple routes.

For each nominated atom, exclude every supplied route that uses it. The
retained statistic counts frames with a surviving route. The lost statistic
counts frames that supported a route before the mask and lack a surviving
route after it. Both use the same frame cohort and weight as the unmasked
family. With a named baseline, the result compares any-route support,
coexistence and mask losses between conditions. The mask tests redundancy
within the fixed set of supplied paths.

```python
from allomt import RouteFamily, compare_ensemble_routes

comparison = compare_ensemble_routes(
    {"condition A": contacts_a, "condition B": contacts_b},
    reference=reference_context,
    routes={"first route": first_route.atoms, "second route": second_route.atoms},
    route_families={
        "site to function": RouteFamily(("first route", "second route"), (masked_atom,))
    },
    baseline="condition A",
)
```

In the analytic control, each individual route has 50% support in two
cohorts. In the exclusive cohort one route is available in every frame.
In the coexisting cohort the two routes appear together in half of the
frames and both are absent in the rest. Masking one route loses support
in half the exclusive frames and preserves family support in the coexisting
frames. A weighted control verifies that partial coverage remains visible.

Use `--route-family` with the ensemble replay to nominate the first
intermediate of each example path. The villin comparison gave the following
results across two groups of ten equally weighted frames.

| Villin outcome | First half | Second half |
| --- | ---: | ---: |
| Neither route present | 1 | 2 |
| Exactly one route present | 9 | 7 |
| Both routes present | 0 | 1 |
| Support lost with the A LYS48 mask | 9 | 5 |
| Support lost with the A THR54 mask | 0 | 2 |

Both villin routes coexist at original structure index 14.
Both fixed TcTIM routes coexist in each deposited structure. When either
A GLU189 or A ARG193 is masked individually, the other route remains
available in both structures. These are observations at the existing 0.8 nm
Cα cutoff.
[Route family execution receipt](../validation/route_family_execution.json) ·
[Analytic controls](../../tests/test_ensemble_routes.py)

### Joining site availability with route support

Use `compare_ensemble_site_availability` to check how often a site meets a
declared geometry criterion and at least one of its supplied routes is
supported in the same conformation. Pass the existing route comparison and
the name of a measured route family. Site observations carry the same prepared
receptor identity and original structure indices, with provenance describing
their source. TopoMT can supply pocket observations, and the caller declares
the site criterion and correspondence across states.

In each ensemble, `True` marks site availability and `False` marks an
observed absence. Missing entries and `None` preserve unknown availability.
An observed absence of either the site or the route establishes joint absence
for that frame. Observing both establishes joint presence. Other incomplete
frames widen the bounds on full-sample simultaneous support. The result
retains original joint-positive indices. Conditional route support also reports
coverage among the frames with known site presence or known site absence.

```python
from allomt import SiteFrameAvailability, compare_ensemble_site_availability

result = compare_ensemble_site_availability(
    comparison,
    site_id="candidate",
    site_definition="One detected pocket spans the declared footprint",
    route_family="site to function",
    availability={
        "condition A": SiteFrameAvailability(
            receptor_a, {0: True, 1: False, 2: None}, geometry_provenance
        )
    },
)
```

An optional `mask_atom` selects a previously evaluated intermediate mask
from the same family. Compare unmasked and masked simultaneous support on the
original ensemble weights. The baseline of the route comparison is reused
for differences in joint support between conditions.

Run the ensemble replay with `--site-availability`. For the TcTIM example,
availability requires one TopoMT `fpocket4` native pocket to contain at least
80% of the fixed `POC-16/1` footprint residues. Both structures have complete
footprint coverage. `POC-16` in 1TCD and `POC-8` in 1SUX each contain all seven
reference residues. Each deposited structure supports a candidate route and
the joint event survives both individual intermediate masks. Local pocket
labels identify detections on their own structures.

The villin check uses the Cα distance criterion between chain A SER43 and
GLY52 at 0.8 nm as an independent geometric control. The marker is absent in
all twenty observed frames. The two windows retain route support in nine and
eight frames, respectively, with zero joint-positive frames in both windows.
In the analytic comparison both marginals are 50% in two ensembles, while
joint support is 50% with aligned events and 0% with separated events.
[Site and route execution receipt](../validation/ensemble_site_availability_execution.json) ·
[Analytic controls](../../tests/test_ensemble_site_availability.py)

## MVP workflow and structural evaluation

`analyze_candidate_sites` accepts the prepared receptor, fixed candidate
selections, geometry scores, functional and control selections, and labeled PRS
responses. It compares three rankings over the same detected candidate set.

| Ranking | Score, greater first |
| --- | --- |
| `geometry` | Unmodified detector score on the prepared receptor |
| `functional_prs` | Minimum of the functional-region mean normalized PRS across available compatible configurations |
| `control_contrast` | Minimum functional-minus-control normalized PRS difference across the reported configurations and controls |

Ranks share positions for exact ties. Missing comparisons remain unranked.
The result keeps the original atom and residue selections, per-configuration
coverage, scores and contrasts. It selects the leading complete contrast and,
when contact/correlation models are supplied, checks its communication routes
and possible graph perturbations. If the selected pocket overlaps the modeled
functional endpoints, the report records that outcome explicitly.

Use `evaluate_site_recovery` with reference residue groups mapped independently
of those rankings. For each adequate mapping, it evaluates Jaccard overlap and
the fraction of mapped reference groups covered by each candidate. All
candidates tied for the highest positive Jaccard at the declared threshold
become reference matches. Every method is judged on the same matches. The
report distinguishes `not_detected`, `rank_miss`, `unranked`, `reference_unresolved`
and `recovered`. For symmetry alternatives the report evaluates each mapping
individually. Unannotated pockets have unknown functional status.

The [frozen panel](../validation/design_panel.json) pins RCSB PDB input hashes,
assemblies, reference ligands, residue correspondences, functional selections,
network settings and the top-three recovery criterion. The runner recomputes
the 4 Å heavy-atom contacts from each bound structure and checks them against
the manifest. TopoMT and ElastNetMT operate on the corresponding apo structures.
The near and far controls use the same number of Cα atoms as the mapped
functional selection, chosen by mean distance to that selection. The analytic
tests exercise known missing, unranked and unresolved inputs. The panel uses
structural reference evidence, and the report keeps functional assay evidence
unavailable when the matched measurements are absent.
[TcTIM/1SUX](https://www.rcsb.org/structure/1SUX) ·
[Glucokinase/1V4S](https://www.rcsb.org/structure/1V4S) ·
[PTP1B/1T49](https://www.rcsb.org/structure/1T49) ·
[Control tests](../../tests/test_design_workflow.py)

Download the six pinned `.pdb` files from the RCSB PDB coordinate download
endpoint into a local input directory. The runner expects `1TCD.pdb`,
`1SUX.pdb`, `1V4T.pdb`, `1V4S.pdb`, `1SUG.pdb` and `1T49.pdb` as named at
`https://files.rcsb.org/download/`. With AlloMT, MolSysMT, TopoMT,
ElastNetMT, PyUnitWizard, and NetworkX available in the documented development
environment, run the [panel command](../../examples/evaluate_design_panel.py).
It checks the coordinate hashes and writes a new JSON report with provider
versions, reference coverage, model failures, scores and route evidence.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/evaluate_design_panel.py \
  --structures /path/to/pinned-pdb-files --output /path/to/new-report.json
```

To pass a selected site to PharmacophoreMT, use `analysis.selected.site_id`
with `analysis.regional.functional.configurations[0].assessment` in
`capture_site_features`. Supply the same chemically prepared receptor, or
explicitly map the selection if preparation changes its atom axis. The
[chemical control](../../examples/site_to_pharmacophore.py) exercises this
handoff with the provider's public feature and hypothesis operations.

The isolated replay evaluated all three cases. The best-overlap candidates
had the following ranks on the frozen settings.

| Case | Detected pockets | Best Jaccard | Geometry rank | Functional PRS rank | Control contrast rank |
| --- | ---: | ---: | ---: | ---: | ---: |
| TcTIM, development | 23 | 0.222 | 5 | 3 | 16 |
| Glucokinase, independent | 35 | 0.105 | 15 | 7 | 33 |
| PTP1B, independent | 19 | 0.176 | 10 | 11 | 7 |

The prepared apo structures covered all annotated reference groups. Two of
the 14 declared glucokinase functional groups lacked Cα atoms in 1V4T. ANM
at 8 and 10 Å had additional zero modes in that structure. The report records
the four affected cutoff/mode combinations and uses the two 12 Å mode
windows for the available mechanical ranks. The 12 Å setting was added to
the planned grid after the numerical preflight and before inspecting any
rankings. All rank criteria and reference residue mappings stayed fixed.
The highest control contrast in glucokinase had overlapping communication
endpoints. TcTIM and PTP1B produced alternative routes for their leading
contrast candidates. The structural panel observed top-three recovery only
for functional PRS in the development case. The retained analysis supports
comparison of methods, with predictive accuracy to be established on larger
independent sets.

The replay used a fresh Python environment with editable hooks disabled,
provider source snapshots at recorded commits and a reused installed package
layer with pinned native extension bytes. The source run and the installed
local candidate wheel produced byte-identical JSON reports. The component's
hosted and published-artifact gates
have their own receiving record. [Execution receipt](../validation/design_panel_execution.json) ·
[Admission status](../ADMISSION.md)

## Matched pocket controls and distal selection

Use `prioritize_matched_sites` with the design analysis when the intended
intervention site must be disjoint from the functional region. Any shared atom
or original residue group excludes a candidate from the distal rankings. The
full analysis retains these pockets and their original scores. Disjointness
describes the declared selections on this receptor.

The `distal_functional_prs` ranking uses the same minimum functional-region PRS
as the MVP, restricted to those disjoint candidates. The `matched_pocket_contrast`
ranking compares each such pocket to other disjoint detected pockets with
comparable PRS. A control must share neither an atom nor a group with the
candidate. Comparability uses the number of modeled source atoms and the mean
distance from each source to its nearest common functional receiver. The
default size ratio is 1.5 for larger over smaller. Pass an explicit length
tolerance and a minimum control count. The same controls are used in every
configuration. Subtract their median functional PRS from the candidate's mean
functional PRS in each configuration, then rank by the smallest excess.

The result records distances, source coverage, peer IDs, exclusions and excess
PRS per configuration. The control pockets have unknown functional status and
can overlap one another. The excess describes the supplied comparison cohort.
The leading matched score determines the candidate for communication analysis.
If matched scores are unavailable, the leading distal PRS candidate provides
an explicit fallback. Both rankings may be evaluated on the unchanged original
candidate IDs and frozen reference mappings.

```python
from pyunitwizard import get_value

from allomt import FunctionalDistances, evaluate_site_recovery, prioritize_matched_sites

matched = prioritize_matched_sites(
    analysis,
    geometry=FunctionalDistances(
        analysis.receptor,
        modeled_source_atoms,
        analysis.regional.functional.receiver_atoms,
        source_to_receiver_lengths,
        distance_provenance,
    ),
    distance_tolerance="0.4 nm",
    get_value=get_value,
    communication_models=communication_models,
    graph_backend=nx,
)
outcomes = evaluate_site_recovery(
    analysis, reference_mappings, additional_rankings=matched.ranks
)
```

The [diagnostic protocol](../validation/matched_site_protocol.json) pins the
original structural panel, a distance tolerance of 0.4 nm and at least three
controls. Run the same example with that optional protocol for both new rankings.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/evaluate_design_panel.py \
  --structures /path/to/pinned-pdb-files --output /path/to/new-report.json \
  --matched-protocol devguide/validation/matched_site_protocol.json
```

| Case | Original functional PRS rank | Distal PRS rank | Matched contrast rank | Matched pockets with a rank |
| --- | ---: | ---: | ---: | ---: |
| TcTIM | 3 | 1 | 1 | 18 of 23 |
| Glucokinase | 7 | 5 | 1 | 25 of 35 |
| PTP1B | 11 | 9 | 8 | 15 of 19 |

Eleven pockets overlapped the functional region and eight lacked enough
controls. The glucokinase selection changed from `POC-28`, which overlapped
functional endpoints, to `POC-15`, which yielded five ranked communication
routes across its available models. The best structural overlap for the
glucokinase reference remained Jaccard 0.105. The original three rankings and
their underlying reports were reproduced byte for byte after removing the
added diagnostic fields. The panel was already observed during design of
this extension and supplies diagnostic evidence. The held-out evaluation below
uses distinct targets. [Execution receipt](../validation/matched_site_execution.json) ·
[Analytic controls](../../tests/test_matched_sites.py)

## Held-out structural recovery

The [held-out manifest](../validation/heldout_design_panel.json) fixes the
structures, assembly, functional receivers and bound-ligand references for three
targets that were absent from the diagnostic replay. The [matched-control
protocol](../validation/heldout_matched_protocol.json) identifies the manifest by
SHA-256. Both were fixed before inspecting ranks, using the same detector,
structural recovery criteria, elastic models and matched-control settings as the
diagnostic replay. SHP2 adds a distinct target in the protein tyrosine
phosphatase family already represented by PTP1B.

- Caspase-7 uses chains A and B of 1K86 and 1SHJ. The reference uses heavy
  atoms of the chain A DICA instance (`NXN`) in 1SHJ and tests both subunit
  correspondences. The functional region is His144 and Cys186 on both subunits.
  The DICA-bound construct carries the engineered D169A substitution.
  [1K86](https://www.rcsb.org/structure/1K86) ·
  [1SHJ](https://www.rcsb.org/structure/1SHJ) ·
  [Catalytic region](https://pmc.ncbi.nlm.nih.gov/articles/PMC2758006/)
- PDK2 uses the RCSB assembly 1 mmCIF files for 2BTZ, 2BU7 and 2BU2. The
  protein chains are A and A-2. One Pfz3 instance (`TF3`, chain B of 2BU7)
  defines the structural reference. The second correspondence exchanges the
  two subunits. The functional region uses ATP heavy-atom contacts within
  4 Å in 2BU2. [2BTZ](https://www.rcsb.org/structure/2BTZ) ·
  [2BU7](https://www.rcsb.org/structure/2BU7) ·
  [2BU2](https://www.rcsb.org/structure/2BU2)
- SHP2 uses chain A of 2SHP and 5EHR with Asp425, Cys459 and Arg465 as
  functional receivers. 2SHP carries three substitutions and contains
  detergent in the deposited structure. The workflow selects amino acids
  only for the receptor and uses chain A SHP099 (`5OD`) contacts from 5EHR as
  the reference. [2SHP](https://www.rcsb.org/structure/2SHP) ·
  [5EHR](https://www.rcsb.org/structure/5EHR)

Use the filenames in the manifest with the RCSB download service and verify
their SHA-256 values. The original replay and the isolated profile each record
their provider revisions. [RCSB download service](https://www.rcsb.org/docs/programmatic-access/file-download-services) ·
[Original environment](../validation/design_panel_execution.json) ·
[Isolated environment](#isolated-installed-mvp-replay)

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/evaluate_design_panel.py \
  --structures /path/to/pinned-structures --output /path/to/new-report.json \
  --manifest devguide/validation/heldout_design_panel.json \
  --matched-protocol devguide/validation/heldout_matched_protocol.json --summarize
```

`summarize_recovery_panel` accepts per-case recovery results and a baseline.
Its overall top-three fraction includes all evaluable cases with a resolved
reference, including detection misses and unranked matches. The conditional
fraction uses cases with an available rank. Failed runs and unresolved
references are reported explicitly. The paired comparison uses only cases
with both ranks and names the cases where only one method returned a rank.
The example uses geometry as the baseline.

| Case | Best Jaccard | Geometry rank | Functional PRS rank | Functional-control contrast rank | Distal PRS rank | Matched-pocket rank |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Caspase-7 | 0.179 | 19 | 3 | 14 | 3 | Unranked (0 controls) |
| PDK2 | 0.667 | 1 | 51 | 13 | 41 | Unranked (1 control per tied pocket) |
| SHP2 | 0.556 | 18 | 26 | 11 | 24 | Unranked (0 controls) |

All three references resolved and had a positive pocket overlap. Geometry,
functional PRS and distal PRS each recovered one of three references in the
top three. Geometry recovered PDK2 and both PRS variants recovered caspase-7.
Functional-control contrast ranked all three references outside the top three.
Matched-pocket contrast assigned ranks to 75 of 113 detected pockets across
the panel and lacked the three required controls for every best-overlap
pocket. Its top-three fraction was zero of three overall and undefined among
ranked references. These observations keep matched contrast available as
optional evidence for pockets with sufficient controls. The three cases
provide descriptive evidence about coverage. The structural endpoint uses
site overlap and carries no functional assay readout.

Four caspase-7 model configurations were unavailable because the 8 Å and
10 Å networks had excess zero modes. Its best pocket had limited residue
overlap despite its PRS rank. For PDK2, eight of 36 ATP-contact receiver
residues lacked Cα coordinates in 2BTZ. The replay preserved these
coverage limits. [Execution receipt](../validation/heldout_panel_execution.json) ·
[Panel summary tests](../../tests/test_recovery_panel.py)

### Isolated installed MVP replay

The replay profile uses Linux x86-64 and Python 3.14.10. The
[explicit Conda lock](../validation/mvp_linux_64_conda.lock) records the base
stack. The [execution receipt](../validation/mvp_isolated_execution.json)
identifies the AlloMT and provider wheels by source revision and SHA-256.
The profile includes the Python packages required by the selected providers,
including NetworkX, and the native MolSysMT and ElastNetMT extensions.
OpenMM 8.6.1 supports the legacy PDB bond inference used by MolSysMT in these
recipes. In a first isolated prefix without OpenMM, `pip check` passed and
the structural panel ran. The 1TCD chemistry template then failed its
connected-component check after the reader retained only declared bonds.
The executed profile pins OpenMM and its Conda dependencies.

The final prefix installed 274 pinned Conda packages and 13 local wheels.
`pip check` passed. Imported Python packages resolved in the new prefix, with
the example drivers loaded from the checkout. The processes loaded shared
libraries from the prefix and the operating system. The TcTIM replay preserved
all ranked decisions, reopened four BTS hypotheses and stopped the malformed
shortlist inputs before creating output. The held-out replay reproduced the
original status and rank for every evaluated method and case, including the
unranked matched-pocket comparisons and the four unavailable caspase-7
configurations.

```bash
mamba create --no-rc --prefix /work/allomt-mvp-env \
  --file /path/to/allomt/devguide/validation/mvp_linux_64_conda.lock
/work/allomt-mvp-env/bin/python -I -m pip install --no-index --no-deps \
  /path/to/profile-wheels/*.whl
/work/allomt-mvp-env/bin/python -I -m pip check
```

Use the wheel set recorded in the receipt. To build another set, use clean
checkouts of the recorded revisions and the build tools in the locked prefix.
Pure Python wheels can be staged with `pip wheel --no-deps --no-build-isolation`.
TopoMT's build writes its tracked version file, so the recorded wheel used the
PEP 517 `build_wheel` backend directly from a clean checkout. The native wheels
used that backend with the pinned Rust lockfiles, a serial Cargo build and the
system C linker. Clear inherited compiler and loader paths to any development
prefix when building and running the native artifacts.

Use the new prefix's Python for the
[TcTIM ranked handoff](#ranked-and-empty-shortlist-handoffs) and
[held-out panel](#held-out-structural-recovery) commands. Run from outside the
checkout with absolute script and manifest paths. Unset `PYTHONPATH` and
`LD_LIBRARY_PATH` and set `PYTHONNOUSERSITE=1` to use the profile's installed
packages. Preserve the pinned structure hashes and the same ranking and
recovery criteria.

## Residue-matched mechanical baseline

`prioritize_residue_matched_sites` uses the receptor's modeled residues as
controls even when few other pockets have a comparable size and location.
Supply self-normalized PRS with one source atom per modeled residue and
distances to the common modeled functional receivers. The candidate must be
disjoint from the functional region and project to the same sources in every
configuration. Candidate and control PRS means use finite responses to every
receiver on that common axis.

For each modeled candidate source, collect every eligible control residue
whose distance to its nearest functional receiver is within the declared
tolerance of the source's corresponding distance. Exclude all groups in the
candidate and functional selections. Use the same control sets in each
configuration and require the minimum support for every source. The expected
site response is the mean of the per-source control medians. Rank candidates
by their smallest observed-minus-expected PRS across configurations. Report
missing geometry, incomplete model coverage and insufficient controls as
distinct outcomes.

The result retains original pocket selections for design review, matched
residue identities, distances and per-configuration responses. The score
describes excess modeled response after matching on proximity to the
functional region. Control residues can recur in different sets and have
unknown functional status. Pocket shape, connectivity and receptor surface
exposure remain outside this matching criterion.

```python
from allomt import evaluate_site_recovery, prioritize_residue_matched_sites
from pyunitwizard import get_value

residue_matched = prioritize_residue_matched_sites(
    responses,
    receptor=analysis.receptor,
    sites={site.site_id: site.atoms for site in analysis.candidates},
    functional_atoms=analysis.functional_atoms,
    geometry=functional_distances,
    distance_tolerance="0.4 nm",
    minimum_controls=3,
    get_value=get_value,
)
recovery = evaluate_site_recovery(
    analysis, reference_mappings, additional_rankings=residue_matched.ranks
)
```

The [residue protocol](../validation/residue_matched_protocol.json) keeps the
0.4 nm tolerance and minimum of three, now applied to each source residue.
It binds the replay to the manifests of the two previously observed panels.
Use the existing example with the extra protocol to compare all rankings on
the same reference matches.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/evaluate_design_panel.py \
  --structures /path/to/pinned-structures --output /path/to/new-report.json \
  --manifest devguide/validation/heldout_design_panel.json \
  --matched-protocol devguide/validation/heldout_matched_protocol.json \
  --residue-protocol devguide/validation/residue_matched_protocol.json --summarize
```

| Case | Geometry rank | Distal PRS rank | Matched-pocket rank | Residue-matched rank | Smallest per-source control set on a best-overlap pocket |
| --- | ---: | ---: | ---: | ---: | ---: |
| TcTIM | 5 | 1 | 1 | 7 | 114 |
| Glucokinase | 15 | 5 | 1 | 2 | 83 |
| PTP1B | 10 | 9 | 8 | 10 | 99 |
| Caspase-7 | 19 | 3 | Unranked | 3 | 20 |
| PDK2 | 1 | 41 | Unranked | 41 | 166 |
| SHP2 | 18 | 24 | Unranked | 27 | 59 |

The residue baseline ranked all 165 distal pockets out of 190 detected
pockets. Every best-overlap reference in the two panels received a rank.
Glucokinase moved into the top three relative to distal PRS. TcTIM moved
out of the top three, and caspase-7 stayed there. Both methods recovered
two of six reference sites in the top three. The contrasting results
provide usable mechanical coverage and leave the relative predictive
value open. These are diagnostic replays because both panels were observed
before the residue protocol was developed. The prior held-out evaluation
applies to the pocket protocol only.
[Execution receipt](../validation/residue_matched_execution.json) ·
[Analytic controls](../../tests/test_residue_matched_sites.py)

## Independent evaluation of residue-matched ranking

The [independent manifest](../validation/residue_holdout_panel.json) introduces
four targets across four families. The [residue protocol](../validation/residue_holdout_protocol.json)
and [pocket protocol](../validation/residue_holdout_matched_protocol.json) bind
the fixed comparison settings to that manifest. The panel and both protocols
were committed before scoring. Use the same 0.4 nm tolerance and three
controls, the original detector and elastic-model settings, and the original
top-three recovery endpoint. Compare paired ranks against distal functional
PRS and retain the geometry and pocket-control ranks as separate results.

- **LFA-1** uses chain A of the isolated αI domain in 1LFA and 1CQP, with
  the five MIDAS residues as functional receivers. The input crystal contains
  manganese, and only the protein coordinates enter the model. Lovastatin
  (`803`) in 1CQP defines the structural reference.
  [1LFA](https://www.rcsb.org/structure/1LFA) ·
  [1CQP](https://www.rcsb.org/structure/1CQP)
- **CDK2** uses the monomeric kinase domain in 1HCL, ATP contacts in 1HCK
  as the catalytic reference region, and EF3019 (`8FI`) in 7S7A for the
  allosteric reference. The two bound-ligand contact sets share Tyr15, Lys33,
  Phe80 and Asp145. [1HCL](https://www.rcsb.org/structure/1HCL) ·
  [1HCK](https://www.rcsb.org/structure/1HCK) ·
  [7S7A](https://www.rcsb.org/structure/7S7A)
- **M2 muscarinic receptor** uses the active, iperoxo-bound chain A of 4MQS
  and the same chain of 4MQT with LY2119620 (`2CU`). Omit the nanobody from
  the receptor model and use the iperoxo contacts in 4MQS as the functional
  region. Tyr426 belongs to both reference contact sets.
  [4MQS](https://www.rcsb.org/structure/4MQS) ·
  [4MQT](https://www.rcsb.org/structure/4MQT)
- **GluA2** uses the N775S ligand-binding-domain dimer from the 6GIV and 6HCC
  assembly 1 mmCIF files. The 6GIV crystal contains glutamate and bromide.
  The two free glutamate instances with group ID 301 define the functional
  region, while TDPAM02 (`FXW`) in 6HCC defines the interfacial reference.
  Use protein chains A and A-2 in 6GIV and A and B in 6HCC, with both subunit
  correspondences checked as in the other symmetric dimers.
  [6GIV](https://www.rcsb.org/structure/6GIV) ·
  [6HCC](https://www.rcsb.org/structure/6HCC)

Case selection included reference contact sets with and without shared
functional residues. This exposes the effect of the distal eligibility rule
on sites close to the declared functional region. Use the same mapped
best-overlap pocket or tied pockets for each ranking. The references are
ligand contact sets, with a 4 Å distance cutoff. The evaluation measures
structural retrieval on the supplied receptor representation.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/evaluate_design_panel.py \
  --structures /path/to/pinned-structures --output /path/to/new-report.json \
  --manifest devguide/validation/residue_holdout_panel.json \
  --matched-protocol devguide/validation/residue_holdout_matched_protocol.json \
  --residue-protocol devguide/validation/residue_holdout_protocol.json \
  --summarize --baseline distal_functional_prs
```

Replay with the providers pinned in the original
[environment receipt](../validation/design_panel_execution.json).

| Case | Best Jaccard | Geometry rank | Functional-control contrast rank | Distal PRS rank | Residue-matched result |
| --- | ---: | ---: | ---: | --- | --- |
| LFA-1 | 0.318 | 7 | 3 | 8 | Unranked, insufficient controls |
| CDK2 | 0.263 | 4 | 18 | Unranked | Unranked, overlaps functional region |
| M2 | 0.500 | 16 | 7 | Unranked | Unranked, overlaps functional region |
| GluA2 | 0.319 | 1 | 12 | Unranked | Unranked, overlaps functional region |

All four reference contact sets mapped fully to their receptor. Each had
a detected pocket with positive overlap. Geometry recovered GluA2 in the
top three and functional-control contrast recovered LFA-1. Both of the
matched-control methods returned zero of four references in the top three
and zero available reference ranks. The residue comparison ranked 60 of 79
detected pockets across the panel. The four best-overlap pockets expose
two coverage limits.

- In LFA-1, two of the modeled sources had one residue control each,
  below the required three. The site had zero eligible pocket controls.
- The best pockets for CDK2, M2 and GluA2 shared two, two and six groups
  with their functional regions, respectively. The GluA2 reference contact
  set was disjoint, while the detected pocket contained 72 groups and
  extended into the functional region of both subunits.

The paired comparison has no jointly ranked reference for residue matching
and distal PRS. Its result characterizes eligibility and control coverage.
The conditional recovery fraction for residue matching is undefined. Use
the residue contrast as optional evidence when a site meets both coverage
conditions. LFA-1, M2 and GluA2 each had unavailable low-cutoff model
configurations, retained in the report. Two full runs produced identical
reports. [Execution receipt](../validation/residue_holdout_execution.json)

## Distal footprints from detected pockets

`extract_distal_footprints` derives site selections when a detected pocket
extends into the declared functional region. Provide residue contacts from
the same prepared receptor, their group coverage and their provenance. The
operation removes all atoms from functional groups and retains connected
components of the remaining pocket groups. Every path stays within the
retained groups of that parent pocket. Different components receive separate
site IDs. The result records atoms removed for functional overlap, atoms
outside contact coverage and components below the requested minimum size.

Each footprint retains only atom indices from its parent pocket. Identical
atom selections across parent pockets share one footprint and all parent
records retain the link. The result supplies site selections for mechanical
assessment and, on a chemically prepared receptor, for the existing
PharmacophoreMT handoff. The parent geometry score describes the detected
pocket. Call `analyze_candidate_sites` with `geometry_scores=None` to assess
the footprints without a geometry ranking.

```python
from allomt import ResidueContacts, analyze_candidate_sites, extract_distal_footprints

footprints = extract_distal_footprints(
    ResidueContacts(
        analysis.receptor,
        covered_group_indices,
        original_group_pairs,
        contact_provenance,
    ),
    sites={site.site_id: site.atoms for site in analysis.candidates},
    functional_atoms=analysis.functional_atoms,
    graph_backend=nx,
    minimum_groups=3,
)
footprint_analysis = analyze_candidate_sites(
    responses,
    receptor=footprints.receptor,
    sites=footprints.sites,
    functional_atoms=footprints.functional_atoms,
    control_regions=analysis.control_regions,
)
```

The [footprint protocol](../validation/distal_footprint_protocol.json) retains
components of at least three groups connected by heavy-atom contacts within
4 Å. The example builds contacts with MolSysMT on the pinned apo frame and
projects its atom pairs onto the prepared receptor group map. Derived scores
reuse the existing PRS models, functional receivers and control criteria.
The original parent analysis remains available in the same report.

Footprints and parent pockets have separate candidate and rank axes. Each
evaluation uses its own best Jaccard overlap against the same full bound-ligand
contact references, including any functional residues in those references.
This replay uses two previously observed panels for diagnosis. It records
localization, coverage and rank on the derived selections.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/evaluate_design_panel.py \
  --structures /path/to/pinned-structures --output /path/to/new-report.json \
  --manifest devguide/validation/residue_holdout_panel.json \
  --matched-protocol devguide/validation/residue_holdout_matched_protocol.json \
  --residue-protocol devguide/validation/residue_holdout_protocol.json \
  --footprint-protocol devguide/validation/distal_footprint_protocol.json \
  --summarize --baseline distal_functional_prs
```

| Case | Parent best Jaccard | Footprint best Jaccard | Parent residue-matched rank | Footprint residue-matched rank |
| --- | ---: | ---: | --- | --- |
| TcTIM | 0.222 | 0.222 | 7 | 7 |
| Glucokinase | 0.105 | 0.105 | 2 | 3 |
| PTP1B | 0.176 | 0.176 | 10 | 10 |
| LFA-1 | 0.318 | 0.318 | Unranked | Unranked |
| CDK2 | 0.263 | 0.176 | Unranked | 11 |
| M2 | 0.500 | 0.476 | Unranked | 14 |
| GluA2 | 0.319 | 0.348 | Unranked | 7 |

The seven cases yielded 161 unique footprints from 156 detected pockets.
The best structural footprint in each case came from a parent that matched
that case's reference. GluA2 retained all 23 reference groups in a footprint
of 66 groups, after removing six shared functional groups from its
72-group parent. CDK2 and M2 had lower best overlap after extraction.
LFA-1 still lacked sufficient residue controls.

Residue matching ranked six of seven reference matches on the footprint
axis. Glucokinase was its only top-three recovery. The operation recovers
mechanical coverage for the three previously excluded pockets, and the
results leave predictive value for new cases open. Removing the footprint
fields reproduced both earlier parent reports byte for byte.
[Execution receipt](../validation/distal_footprint_execution.json) ·
[Analytic controls](../../tests/test_distal_footprints.py)

## Spectral evidence for prioritizing distal footprints

`assess_spectral_site_evidence` takes ElastNetMT `ModeShiftScan` results
and maps them onto fixed AlloMT site selections. ESSA uses ElastNetMT's
aggregation of the observed residue shifts. The mechanical APOP rank uses
only the mean percent shift from perturbing each whole selection. Each
measurement retains its units,
missing groups and the provider's scan parameters, original node map and
attribution. Full modeled group coverage is required for a rank.

ESSA and APOP report sensitivity in low-frequency modes. PRS adds a
response at the declared functional region. `combine_site_ranks` compares
the two kinds of evidence using the sum of equally weighted ranks. It first
recalculates each rank on the common scored cohort, preserves ties, and
records the missing methods for excluded sites. The rank sum is an ordinal
comparison with the stated methods and cohort.

```python
from allomt import assess_spectral_site_evidence, combine_site_ranks

spectral = assess_spectral_site_evidence(
    footprints.receptor,
    footprints.sites,
    essa=essa_scan,
    apop=apop_scan,
)
combined = combine_site_ranks(
    {
        "residue_prs": residue_priorities.ranks["residue_matched_contrast"],
        "essa": spectral.ranks["essa_mean_shift"],
    }
)
```

The [spectral protocol](../validation/spectral_evidence_protocol.json) pins
two existing footprint reports. The replay verifies the receptor and uses
exactly the recorded footprints, original bound contact references and
recovery thresholds. The protocol selects PTP1B, LFA-1, CDK2 and M2, the
four receptors with fewer than 300 Cα nodes. It limits the cost of this
diagnostic run while using every recorded footprint for each included case.
The GNM uses Cα nodes, an isolated boundary and a
10 Å cutoff. ESSA matches 10 reference modes against 15 candidates after
augmentation with each residue's observed heavy atoms. APOP uses an
internal spring of 10 and matches five reference modes against 15
candidates. Scores come from the public ElastNetMT operations with
certified partial spectra. The example supports bounded case-level
parallelism through `--workers`.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python examples/evaluate_spectral_panel.py \
  --baseline-report /path/to/pinned-footprint-report.json \
  --structures /path/to/pinned-structures \
  --protocol devguide/validation/spectral_evidence_protocol.json \
  --output /path/to/new-spectral-report.json --workers 3
```

| Case | Footprints | Residue PRS rank | ESSA rank | Mechanical APOP rank | PRS + ESSA | PRS + APOP |
| --- | ---: | --- | ---: | ---: | --- | --- |
| PTP1B | 20 | 10 | 4 | 6 | 4 | 5 |
| LFA-1 | 11 | Unranked | 1 | 1 | Unranked | Unranked |
| CDK2 | 31 | 11 | 10 | 28 | 4 | 23 |
| M2 | 16 | 14 | 6 | 1 | 13 | 6 |

Both spectral methods scored all 78 footprints. ESSA recovered one of the
four references in the top three and mechanical APOP recovered two. Residue
PRS and both equal-weight combinations recovered zero. LFA-1 lacked
sufficient residue PRS controls for either combination and both spectral
methods ranked its structural match first. The paired comparisons keep the
original reference matches and their Jaccard scores.

Across cases, the within-case Spearman correlation between APOP shift and
footprint group count ranged from 0.45 to 0.89. The corresponding ESSA
correlations ranged from −0.18 to 0.64. These descriptive results support
retaining the individual mechanical scores alongside the optional rank
combinations. This replay characterizes the recorded cases and a single
GNM setting. The provider checks also verified a live-to-archive round trip
and checked the dense and certified sparse shifts on small ESSA and APOP
selections.
[Execution receipt](../validation/spectral_evidence_execution.json) ·
[Analytic controls](../../tests/test_spectral_evidence.py)

## Size comparisons for mechanical APOP

`prioritize_apop_size_adjusted` takes the mechanical APOP measurements
from one scan on the same receptor, with one modeled node per residue
group. It exposes two alternative geometric comparisons on the original
site IDs.

- `apop_shift_per_pair` divides the mean percent shift by the number of
  unordered pairs among a site's modeled nodes. It measures the shift per
  perturbed pair under the same APOP protocol.
- `apop_size_matched_excess` subtracts the median raw shift of candidate
  sites with disjoint groups and a similar modeled group count. The replay
  requires at least three controls and a larger-to-smaller size ratio at
  most 1.5. The result records the control IDs, median and unavailable scores.

These are descriptive adjustments for candidate size. The per-pair score
uses the number of pairs while the physical effect of each pair still
depends on its position and pre-existing spring. Both alternative rankings
use complete group coverage and require at least two modeled nodes. The
raw APOP measurement remains available with the two control-based views.

```python
from allomt import prioritize_apop_size_adjusted

size_adjusted = prioritize_apop_size_adjusted(spectral)
```

The [size protocol](../validation/apop_size_protocol.json) uses the recorded
structural footprint matches and permits the previous spectral reports.
The [APOP probe](../validation/apop_probe_protocol.json) adds TcTIM,
glucokinase and GluA2 without running ESSA. For GluA2 the five GNM reference
modes qualified and the 15-candidate window crossed an unresolved cluster.
The [numerical coverage protocol](../validation/apop_glua2_protocol.json)
checks a window of 20 candidate modes on that case.

```bash
python examples/evaluate_apop_size.py \
  --baseline-report /path/to/pinned-footprint-report.json \
  --spectral-report /path/to/compatible-apop-report.json \
  --protocol devguide/validation/apop_size_protocol.json \
  --output /path/to/new-size-report.json
```

| Case | Mechanical APOP rank | Shift-per-pair rank | Size-matched excess rank |
| --- | ---: | ---: | --- |
| PTP1B | 6 | 6 | 6 |
| LFA-1 | 1 | 1 | Unranked |
| CDK2 | 28 | 12 | 16 |
| M2 | 1 | 12 | Unranked |
| TcTIM | 4 | 1 | 2 |
| Glucokinase | 27 | 27 | 29 |
| GluA2 with the 20-candidate window | 1 | 20 | Unranked |

Across the six cases with the 15-candidate window, the within-case Spearman
correlation with group count ranged from 0.45 to 0.89 for raw shifts and
from −0.19 to 0.18 for shifts per pair. Both ranks covered all 137
footprints. Each recovered two references in the top three. Raw APOP
recovered LFA-1 and M2. The per-pair ranking recovered LFA-1 and TcTIM.
The matched excess ranked four references and recovered TcTIM in the top
three. The reference footprints for LFA-1 and M2 had zero size controls.

GluA2 completed with 20 candidate modes. Its 66-group reference footprint
ranked first by raw shift and twentieth by shift per pair. It also had
zero size controls. The numerical coverage replay is reported separately
from the common 15-candidate window. The size comparison reruns from
the saved reports with the Python standard library and AlloMT, preserving
the structural matches and original raw APOP ranks.
[Execution receipt](../validation/apop_size_execution.json) ·
[Analytic controls](../../tests/test_apop_size.py)

## Provider boundary checks

The [executable handoff example](../../examples/site_to_pharmacophore.py) uses
public APIs in the source development environment. It builds an elastic model
of a prepared eight-atom chemical control, assesses DCI through AlloMT in the
declared receiver order and passes the original aromatic atom selection through
`capture_site_features` to PharmacophoreMT. It reuses the inventory with budgets
of one and two. The first run returned one hypothesis with incomplete enumeration.
The second returned both complementary hypotheses, retaining the receptor atom
indices. AlloMT evaluated two control poses against the returned hypotheses and
retained incomplete coverage for the one-hypothesis batch. With both hypotheses,
one of the four pairs matched. Its assignment retained the mapped ligand and
receptor atom identities. The placed-pose workflow was replayed against MolSysMT
source `cf88578`, ElastNetMT `36aa41f` and PharmacophoreMT `c36c350`.
[PharmacophoreMT receptor modeling guide](https://git.uibcdf.org/MolI/pharmacophoremt/src/commit/1b4f9c4863da24522bc11408e686fbdd4283c825/docs/content/cookbook/structure_based_modeler.md)

The saved 1TCD handoff also exercised 13 mapped pocket source atoms on chain A
and two declared receiver controls on chain B. On that raw PDB, a feature
request that included hydrophobicity returned MolSysMT's incomplete-connectivity
error. The executable `capture_site_features` path propagated the same diagnostic
on replay. Use a chemically prepared source for the pharmacophore handoff. When
preparation changes the atom order or adds atoms, preserve the correspondence
from the mechanical and pocket selections to the prepared receiver context.
The implemented assessment was also checked on all 72 saved PRS archives.
For a selected mapped pocket and two receivers per case, the control verified
source membership, original selection, off-diagonal raw means and provider DCI
in the full, relaxed, isolated and cross-chain analyses.
[Saved 1TCD reference](../research/1tcd_study_plan.md#evidence-received)

The paired comparison replayed 36 full-versus-relaxed and full-versus-isolated
cases from that handoff with ElastNetMT `36aa41f` and MolSysMT `cf88578e1`.
It checked the mapped pocket source membership, the original selections and
two control receivers per comparison. All 72 receiver changes agreed with
independent means of the matched finite off-diagonal differences. The unit
tests also exercise reordered atoms, undefined changes and incompatible inputs.
[Paired comparison tests](../../tests/test_site_comparison.py)

The site prioritization replayed 18 full-dimer PRS archives across cutoff and
mode settings, nine for each chain, with two control receivers per chain. The
public readers used ElastNetMT `8361603` and MolSysMT `a8bf1f17a`.
Each run assessed the same 23 TopoMT selections. For each chain, 14 sites had
complete normalized PRS on the modeled pairs and nine lacked a projected
source. The replay checked all 252 scores and ranks directly against the saved
PRS matrices and confirmed that the attached ESSA and APOP scores, original
site selections and unranked entries stayed associated with their site IDs.
[Prioritization tests](../../tests/test_site_prioritization.py)

Run `python examples/site_to_pharmacophore.py` with the provider source revisions
and dependencies identified above available in a development environment. The
example qualifies the exercised calls on these source inputs.

## 1TCD tool pilot

R04 proposes an exploratory comparison of tools against the agreed needs before
choosing the implementation order. The
[1TCD study plan](../research/1tcd_study_plan.md) covers the wider set of scientific
questions and their evidence requirements. Use the author-assigned biological
assembly of TcTIM (chains A+B) as the primary structure. Use A and B extracted from the
same coordinates as sensitivity controls. The crystal structure has 497 modeled
Cα atoms, with 248 in A and 249 in B. A published TcTIM study discusses an
inhibitor at the dimer interface and uses structural modeling to investigate the
mechanism. Its interface evidence can guide a retrospective comparison once the
reference and its residue mapping are defined. The isolated chains model removal
of a subunit from the crystal coordinates. [RCSB 1TCD](https://www.rcsb.org/structure/1TCD),
[TcTIM study](https://pubmed.ncbi.nlm.nih.gov/26190635/).

### Tool-to-need crosswalk

This pilot matrix uses the [resource catalogue](../discussions.md) for existing
review pointers. It records the role and run status of each candidate for 1TCD.

| Candidate | Relevant needs and observable | 1TCD evidence or prerequisite |
| --- | --- | --- |
| ElastNetMT GNM and ANM | N04, P08. Baseline fluctuations and normal modes from a structure. | Executed for A+B, A and B. |
| ProDy PRS | N02, N04, P03. Mechanical response between nodes and effectiveness/sensitivity profiles. | Executed for A+B, A and B. Generic ENM work is coordinated with ElastNetMT. [PRS manual](https://www.bahargroup.org/prody/manual/reference/dynamics/perturb.html) |
| ProDy ESSA | N01, N04, P08. Residue ranking from shifts of low-frequency modes after model perturbations. | Executed for A+B, A and B. [ESSA tutorial](https://bahargroup.org/prody/tutorials/essa_tutorial/intro.html) |
| TopoMT fpocket4 | N01, P01. Candidate pocket geometry from a supplied structure. | The pilot detected pockets independently on A+B, A and B with the native implementation. The restart comparison projects one dimer set to the chain controls. |
| APOP | N01, N04. Pocket ranking by changes in mode frequencies and pocket hydrophobicity. | Reviewed in upstream source during the pilot. ElastNetMT delivered APOP-style scoring of fixed pockets in R06. [Method paper](https://academic.oup.com/bioinformatics/article/39/5/btad275/7146498) · [Provider response](https://git.uibcdf.org/MolI/elastnetmt/issues/10#issuecomment-12519) |
| PASSer | N01, N06. ML ranking of candidate pockets. | Candidate for the next pocket comparison. Record the exact model and returned chain/pocket identities, and check for training overlap before evaluating accuracy. [Official service](https://passer.smu.edu/) |
| Ohm and AlloSigMA 2 | N02, N04, P03. Communication hypotheses or model-derived energetic responses from structure. | Candidate routes for distinct scientific endpoints. Verify assembly preservation and execution/access terms. [Ohm](https://www.nature.com/articles/s41467-020-17618-2), [AlloSigMA 2](https://doi.org/10.1093/nar/gkaa338) |
| AlloViz and CARDS | N05, P08. Interaction networks or statistical coupling from a sampled trajectory. | Needs matched topology and trajectories. AlloViz is a GPL-3.0 reference. [AlloViz](https://pmc.ncbi.nlm.nih.gov/articles/PMC11087696/), [CARDS](https://pmc.ncbi.nlm.nih.gov/articles/PMC5934993/) |
| MoCHI | N13, P04. Fit interpretable energetic and epistatic models to mutational measurements. | Needs appropriate measurements and a declared model. [MoCHI](https://doi.org/10.1186/s13059-024-03444-y) |
| Sabueso, ASD and primary studies | N03, P02, P07. Retrieve reports and attach experimental context, including specific probes, endpoints and conditions. | Primary TcTIM study identified. ASD coverage and source rights for this case are pending. AlloBench is a candidate for evaluation beyond 1TCD. [ASD](https://doi.org/10.1093/nar/gkad915), [AlloBench](https://doi.org/10.1021/acsomega.5c01263) |

### Pilot observations, 2026-11-23

The MolSysMT fixture `molsysmt/data/pdb/1tcd.pdb` at revision
`be9aadc06bdb6e5ad2da3dcf35736a24d6ac0b44`
has SHA-256 `6a67597ad4d07d36fad72c7059a80b2297dc1218291b06261cae1f072e3c204d`.
The provider source runs used Python 3.14.10 in `MolI_dev@3.14`, with ElastNetMT
`512698191478d021fda41bf750ebd79e1c806ce1` and TopoMT
`a67834f32021136a5a554333ba4debffc1dfaac2`. TopoMT was imported from source.
ProDy 2.6.1 ran in an isolated temporary overlay with Python 3.12.9 and the
[published Linux wheel](https://pypi.org/project/ProDy/2.6.1/#files).
The calculations used one native thread.

| Executed route | A+B | A isolated | B isolated |
| --- | ---: | ---: | ---: |
| ElastNetMT GNM, Pearson correlation with crystallographic Cα B-factor profile | 0.555 | 0.153 | 0.468 |
| ElastNetMT ANM, lowest non-rigid eigenvalue in model units | 0.07785 | 0.18882 | 0.17890 |
| ProDy PRS, shape of the finite response matrix | 497 × 497 | 248 × 248 | 249 × 249 |
| ProDy ESSA, number of finite per-residue z-scores | 497 | 248 | 249 |
| TopoMT fpocket4 native, count of geometric pockets | 23 | 13 | 13 |

- ElastNetMT used Cα nodes, vectorized engines, an 8 Å GNM cutoff and a 12 Å ANM
  cutoff. At matched positions within each chain, the GNM correlation rises
  from 0.153 to 0.618 for A and from 0.468 to 0.700 for B when the model includes
  the partner chain. The B factors come from the dimer crystal, so this compares
  model descriptions of the same observed structure.
- ProDy PRS used Cα ANM models with 20 modes and a 12 Å cutoff. Restricting
  each dimer profile to the corresponding chain, Spearman rank correlations
  against the isolated-chain profiles were 0.706/0.704 (effectiveness, A/B)
  and 0.528/0.525 (sensitivity, A/B). These whole-model profiles also differ
  in the set of residues contributing to the averages. The matrix records
  normalized mechanical responses.
- ProDy ESSA used protein heavy atoms, GNM, ten modes and a 10 Å cutoff.
  Spearman rank correlations for dimer versus the corresponding isolated-chain
  z-scores were 0.848 for A and 0.854 for B.
- TopoMT used `get_topography(method='fpocket4', implementation='native')` with
  protein-only selections. The wrapper route stopped because the `fpocket`
  executable was absent. The independent Pocketeer probe stopped because
  `biotite` was absent. The count describes the executed native geometry route.

The observations support treating assembly and chain identity as explicit inputs
when comparing predictions. B-factor correlation measures a fluctuation profile,
PRS and ESSA report model-specific mechanical quantities, and the pocket count
describes geometry. Assessing a predicted allosteric site requires a mapped
reference region and a declared evaluation criterion. Functional direction
requires intervention-specific evidence.

For a first ranking comparison, map the literature-supported reference on A+B,
then evaluate recovery and rank against a geometric baseline using the same
residue identities. Compare pocket rankings on a common pocket set when the
tools allow it and record end-to-end differences where they generate their own
pockets. Preserve implementation, version, evidence and resource cost per route.
This comparison supplies a reference assessment for the relevant tools.

## Acceptance

- Accept a declared functional region and candidate site for a prepared receptor
  in one molecular frame, with provider inputs and settings documented.
- Expose a minimal reusable operation with mapped site and receiver identities,
  a mechanical response and its provenance, and a receptor selection usable by
  a pharmacophore feature operation.
- Verify source and receiver direction, repeated residue IDs across chains,
  undefined response and missing chemical preparation. Exercise an independently
  usable saved-result route where the provider archives contain the required
  correspondence and method evidence.
- Compare normalized response across two prepared states with an explicit atom
  map, matched model settings and visible projection coverage.
- Prioritize candidates on common functional receivers over labeled settings
  with comparable site coverage, visible unranked outcomes and retained atom
  selections for the provider handoff.
- Report the contrast on a declared functional endpoint using matched inputs,
  explicit units, and distinct bounded, unresolved and missing outcomes.
- Compare directional force response to aligned structural motion on exact atom
  matches, with visible observation coverage and recorded force provenance.
- Check preferential response against explicit controls on matched model
  settings and preserve the chosen candidate through the follow-up comparison.
- Compare alternative mapped residue routes across structural or model settings,
  explain missing route evidence and check route-specific perturbations.

Repository receiving remains uibcdf/allomt#1. The
[admission record](../ADMISSION.md) tracks the completed central admission and
the separate member receiving evidence.
