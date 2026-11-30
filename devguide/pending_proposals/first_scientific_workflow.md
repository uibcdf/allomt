---
summary: Select the first bounded allostery workflow and specify its scientific contract.
issue: uibcdf/allomt#2
status: active
opened: 2026-11-15
closed:
verification: inspected
area: [scientific-design]
guard:
normative:
blocked_by: []
supersedes: []
---

# First scientific workflow

The broader researcher-needs and design discussion is maintained under
uibcdf/allomt#3 in [the need inventory](../RESEARCHER_NEEDS.md) and
[discussion history](../DESIGN_DISCUSSION.md). This issue selects a later first
bounded increment; it does not define or limit the complete product scope.
R03 explicitly keeps objective exploration broad and open to multiple conceptual
approaches. Selecting this increment is not a prerequisite for exploring goals
or other applications. See [accepted objectives](../OBJECTIVES.md) and
[component responsibilities](../COMPONENT_RESPONSIBILITIES.md).

## Provider handoff and first-workflow planning

ElastNetMT reported its source handoff on 2026-11-29. The source and saved-result
review support resuming the 1TCD study design. AlloMT #2 is active for selecting
the first workflow. The proposed case study evaluates pocket rankings against
a mapped 1SUX reference and assesses the mechanical response at catalytic
regions. Its results will inform the first implementation contract.
[Provider response](https://git.uibcdf.org/MolI/elastnetmt/issues/10#issuecomment-12519) ·
[1TCD restart plan](../research/1tcd_study_plan.md#resuming-the-study)

## What

Select one concrete biological question, representative input, method and useful
output before implementing AlloMT's first scientific operation. No numerical
method or broad result framework has been selected.

## How

Use [the scope](../SCIENTIFIC_SCOPE.md) to define applicable molecular identities,
selections and correspondence, states/frames, quantities, parameters, provenance,
uncertainty, negative/unsupported outcomes and interpretation limits. Inspect
existing provider APIs and place missing capabilities with their actual owners.

## Why

The prediction/characterization goal needs a method-specific, reproducible
scientific contract. A contact, score, correlation or elastic mode must retain
its actual meaning; source execution alone cannot establish a mechanism.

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
Use these results to discuss a first deliverable and its validation under #2.

## Acceptance

- A first workflow, input and method are explicitly selected and documented.
- A minimal public operation and result contract fit that workflow.
- Provider reuse and any linked provider issues are concrete.
- A reproducible example and meaningful numerical/scientific checks include a
  negative or unsupported case and state their evidential limits.

Repository receiving remains uibcdf/allomt#1. The
[admission record](../ADMISSION.md) tracks the completed central admission and
the separate member receiving evidence.
