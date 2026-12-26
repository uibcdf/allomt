# 1TCD allostery study plan

This protocol uses triosephosphate isomerase from *Trypanosoma cruzi* (TcTIM)
as a reference system. Use its inputs and the saved provider results to
validate reusable AlloMT tools for candidate sites, communication between
regions and functional interpretation. R07 defines the current development
priority for pharmacophore-guided design in the first workflow record.
[First development increment](../archive/first_scientific_workflow.md) ·
[Design issue](https://git.uibcdf.org/MolI/allomt/issues/3),
[First implementation issue](https://git.uibcdf.org/MolI/allomt/issues/2),
[R04 design discussion](../DESIGN_DISCUSSION.md#r04--tool-catalogue-and-exploratory-comparison-2026-11-23),
[Pilot observations](../archive/first_scientific_workflow.md#pilot-observations-2026-11-23).

## Study status

The reference protocol was reviewed on 2026-11-29 after the ElastNetMT handoff.
The source candidate `1416d4e` is included in the verified ElastNetMT `main`
at `36aa41f`.
Use the handoff commit for a like-for-like replay. The `0.2.0` development tag
predates the handoff. The provider issue remains open.
[Handoff in ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10#issuecomment-12519) ·
[Provider API and validation record](https://git.uibcdf.org/MolI/elastnetmt/src/commit/1416d4e2be3f66666b3a66066eafeace170dfc5d/devguide/modernization_plan.md#provider-handoff-for-topomt-and-allomt)

### Evidence received

The provider example detects 23 TopoMT `fpocket4` pockets once on the 1TCD
biological dimer. It projects their memberships to A and B and keeps their
original dimer hydrophobicity. It reports GNM ESSA and APOP-style scores,
within-chain PRS in the full, relaxed and isolated contexts, and cross-chain
PRS in the full dimer. ESSA scans the union of mapped pocket groups.

| Context | ESSA groups scanned | APOP pockets scored | Pockets without mapped nodes |
| --- | ---: | ---: | ---: |
| A+B | 209 | 23 | 0 |
| A | 107 | 14 | 9 |
| B | 102 | 14 | 9 |

The receiving review matched the saved `report.json` SHA-256
`0dd69a027d59a6f2260ccdb95babad2858785a0071714d985789288e33220b35` and used
the public readers to reopen 72 PRS and six score archives. The checks confirmed
the declared source and receiver mappings, pocket coverage, ESSA means and
APOP score composition from the saved arrays. This was a readback of the
provider's source run. Its runtime metadata reports ElastNetMT `0.1.0` and a
TopoMT revision marked `.dirty`. Capture clean source commits, runtime versions
and the native binary identity separately during replay.
[Executable example](https://git.uibcdf.org/MolI/elastnetmt/src/commit/1416d4e2be3f66666b3a66066eafeace170dfc5d/examples/subsystem_prs_1tcd.py)

The source handoff also exposes ESSA2, force response, mode comparison, generalized
ANM and mapped conformer sampling. The first comparison uses the fixed-pocket
scoring and response APIs. Later geometry studies can use the sampling APIs.
[Provider API index](https://git.uibcdf.org/MolI/elastnetmt/src/commit/1416d4e2be3f66666b3a66066eafeace170dfc5d/devguide/modernization_plan.md#provider-handoff-for-topomt-and-allomt)

### Resuming the study

These comparisons are available as reference exercises when validating the
relevant tools. The current implementation sequence is maintained in AlloMT #2.
[Development sequence](../archive/first_scientific_workflow.md#how)

An MVP feasibility check recomputed native `fpocket4` scores on the pinned
1TCD fixture. TopoMT returned 23 finite scores. Each archived pocket matched
one recomputed pocket by exact atom membership. The loaded development
runtime reported `0.5.0+590.g8567b85.dirty`.

The local MolSysMT 1SUX fixture has SHA-256
`f974f24b2a9212239266c7d6e55b65f7f7e9bb2f18f90e4057392df1007a8ac3`.
With a 4 Å heavy-atom contact check, the deposited BTS instance contacted
three amino acid groups across chains A and B. All three deposited chain,
residue number and name combinations also appeared in the apo fixture.
The [BTS comparison](../site_recovery_references.md) used the PDB files
in the [design panel](../validation/design_panel.json). It verified the
assembly and residue correspondence for those files and compared the
deposited mapping with and without subunit exchange.
[Proposed MVP acceptance](../ROADMAP.md#proposed-mvp-acceptance-milestone)

The proposed first question is whether elastic-network scores improve the
prioritization of a crystallographically located interface pocket on apo 1TCD,
and which mechanical responses a perturbation of that pocket produces near
the catalytic regions.

1. **Map the structural and functional references.** Use the 1SUX ligand
   BTS as a proposed primary localization reference. Define its contact groups
   by a heavy-atom distance of at most 4 Å in biological assembly 1. Map them to
   chain and residue identities in 1TCD by sequence and structural correspondence,
   and record unmapped groups and any symmetry-equivalent mappings. Fix the
   comparison and the catalytic receiver groups for both chains before ranking.
   Preserve bt10 as a separate published, docking-based localization hypothesis.
   [1SUX](https://www.rcsb.org/structure/1SUX) ·
   [Compound 8 study](https://pubmed.ncbi.nlm.nih.gov/15321726/) ·
   [bt10 study](https://pubmed.ncbi.nlm.nih.gov/26190635/)
2. **Replay the provider baseline with pinned inputs.** Start with the documented
   `python -m examples.subsystem_prs_1tcd OUTPUT_DIRECTORY --cutoffs 12 --mode-counts 5`.
   This bounds the ANM response run. Pocket scoring uses 8 Å GNM, with the
   provider's ESSA aggregation and APOP's five reference and nine candidate
   modes. Explicitly use `pbc=False` for the biological assembly. Verify the
   497 Cα identities, the input hash, the fixed TopoMT memberships, the mapped
   chain coverage and the result archives. The provider audit found crystal-box
   contacts in the exploratory setup. Any numerical comparison with that pilot
   needs matched boundary conditions, node sets, cutoffs and mode windows.
   [Provider boundary audit](https://git.uibcdf.org/MolI/elastnetmt/src/commit/1416d4e2be3f66666b3a66066eafeace170dfc5d/devguide/modernization_plan.md#scientific-baseline) ·
   [Exploratory settings](../archive/first_scientific_workflow.md#pilot-observations-2026-11-23)
3. **Compare rankings for the same dimer pockets.** Retain the native fpocket
   `score` as the detector baseline during replay, alongside the memberships
   and hydrophobicity. Compare it with ESSA pocket means and APOP mechanical,
   hydrophobic and combined scores. Select the pocket or ties
   with the largest positive mapped Jaccard overlap with the reference before
   using their ranks. Report overlaps, reference coverage, ranks and top-three
   recovery. Record a reference without an overlapping pocket as a coverage
   miss. Chain projections retain missing memberships explicitly. Their z
   scores and ranks use different cohorts, so compare raw shifts and mapped
   coverage when assessing the effect of isolating a chain.
4. **Characterize mechanical response.** Use `perturbation_response` and
   `compare_subsystem_response` with declared pocket sources and catalytic
   receivers. Compare within each chain in the full, relaxed and isolated
   contexts, and A-to-B and B-to-A in the full dimer. Include comparison pockets
   with similar size and distance to the receivers. Report raw and normalized
   responses, and check stability over the provider's cutoff and mode grid
   before making a robustness claim. When using DFI or DCI, record the source
   population. DCI's functional selection is on the source axis.
5. **Decide the first AlloMT workflow from the evidence.** Produce a reproducible
   case study with the reference mapping, per-pocket results, mechanical response
   summaries, settings and provenance. If the elastic scores add useful ranking
   information in this case, use that result to specify a pocket-prioritization
   contract. If the strongest result is a reproducible response profile, propose
   characterization of a supplied pocket or region as the first workflow.
   Interpret the reported inhibition with the ligand, assay and association
   evidence. Claims about ranking accuracy beyond 1TCD require independent cases.
   [AlloMT #2](https://git.uibcdf.org/MolI/allomt/issues/2)

## Reference system and evidence

- Use the author-assigned **A+B biological dimer** as the primary structural
  reference. RCSB reports 497 modeled residues in the 1.83 Å crystal structure.
  Retain the exact coordinate revision, assembly, chain IDs, residue numbering,
  missing coordinates and preparation decisions. Map the catalytic regions in
  both subunits, the interface and each literature-supported candidate region
  to this reference. [RCSB PDB 1TCD](https://www.rcsb.org/structure/1TCD).
- Use the extracted chains **A and B** as separate controls for sensitivity to
  subunit removal. Compare matched residues in each chain and retain the input
  coordinates. A measured monomer condition or a relaxed monomer model would
  provide a separate comparison. Keep measured structures and modeled complexes
  identifiable in the input inventory.
- Use the crystallographic BTS site in 1SUX to anchor the proposed interface-site
  comparison. 1TCD and 1SUX link to UniProt P52270 and have different deposited
  sequence lengths, so transfer contacts with an explicit correspondence. The
  experiment locates the binding site. The accompanying inhibition data include
  evidence of altered association, which is a competing explanation for the
  functional effect. Use bt10's docked starting poses to evaluate a separate
  hypothesis. [1TCD](https://www.rcsb.org/structure/1TCD) ·
  [1SUX](https://www.rcsb.org/structure/1SUX) ·
  [Compound 8 study](https://pubmed.ncbi.nlm.nih.gov/15321726/) ·
  [bt10 study](https://pubmed.ncbi.nlm.nih.gov/26190635/)
- Preserve each study's molecular state, intervention, assay conditions and
  endpoint. A separate study reports inhibition and an altered interface
  structure for a different intervention. [Olivares-Illana et al.](https://doi.org/10.1371/journal.pntd.0000001)
- The exploratory pilot already produced GNM and ANM results, PRS matrices,
  ESSA residue scores and TopoMT pocket counts for A+B, A and B. Use the recorded
  versions and settings when comparing with those observations. The B-factor
  comparison uses the dimer crystal as its reference. A site-recovery comparison
  requires an independently mapped site reference.
  [Pilot results and provenance](../archive/first_scientific_workflow.md#pilot-observations-2026-11-23).

## Mechanistic hypotheses

Study whether an intervention changes the mean geometry or state populations of
the catalytic region, alters its fluctuations around a similar mean structure,
or shifts the dimer population. These effects can coexist. Distinguish the
response within a retained dimer from changes in assembly by examining activity,
structure, dynamics and oligomeric state under matched conditions. Test direct
orthosteric occupancy, loss of folding or stability, and assay interference as
alternative explanations when they are plausible for the intervention.
[Dynamic allostery model](https://pubmed.ncbi.nlm.nih.gov/6544679/),
[Experimental example of dynamic allostery](https://www.nature.com/articles/nsmb1132).

## Study fronts

The need and objective IDs refer to the [negotiated needs](../RESEARCHER_NEEDS.md)
and [accepted extensions](../PROPOSED_EXTENSIONS.md). Use the
[tool catalog](../discussions.md) and [method review](../METHODS_AND_TOOLS.md) to
select candidate routes for each question.

| Front | Question in TcTIM | Inputs and expected result |
| --- | --- | --- |
| Published structures, ligands and assays (N03, P07) | What is known about where reported ligands act and how TcTIM responds? | Use the PDB, primary studies and candidate sources such as ASD through Sabueso where supported. Record the construct, assembly, intervention, site, conditions, endpoint and evidence for each claim. Maintain a mapped reference for the active regions and any supported distal sites. |
| Pocket geometry and cryptic sites (N01, P01) | Which pockets or tunnels exist in A+B, depend on the interface, or appear in other conformations? | Use TopoMT on the prepared structure and on comparable conformations when available. Map pocket membership to chain and residue IDs and describe geometry and state dependence. Record which pocket definitions are shared across comparisons. |
| Elastic-network models (N01, N02, N04, P08) | Which perturbations affect motion or response within a chain or across the interface? | Use ElastNetMT for GNM/ANM baselines, PRS, ESSA and APOP-style scores on mapped selections. Compare rankings on fixed TopoMT pockets and use the full, relaxed and isolated contexts to study assembly sensitivity. |
| Contact and interaction networks (N02, N08) | What routes might connect the interface or another candidate region to each catalytic site? | Compare structure-based hypotheses from tools such as Ohm with alternatives from different graph definitions. Retain source, destination, residue or atom resolution, edge definitions and sensitivity to assembly. Report path hypotheses and robustness across definitions or states. [Ohm](https://www.nature.com/articles/s41467-020-17618-2). |
| Machine learning for site prediction (N01, N06, P07) | Does a learned pocket ranker recover a mapped reference region, and how does its ranking compare with geometry and elastic scores? | Use a candidate such as PASSer. Record the model, submitted and analyzed chains, generated pockets, output score meaning and known training-set overlap. The web form requests a chain, so establish the actual treatment of the partner subunit before comparing its output with A+B. [PASSer](https://passer.smu.edu/). |
| Sequence evolution (N02, N13) | Do residues in candidate regions show evolutionary relationships with catalytic or interfacial regions? | Build a suitable homolog alignment and map positions to 1TCD. Explore conservation and methods such as statistical coupling analysis. Check phylogenetic redundancy and conservation baselines. Report family-level hypotheses with alignment coverage and mapping uncertainty. [Protein sectors](https://pmc.ncbi.nlm.nih.gov/articles/PMC3210731/). |
| Structural ensembles and generative models (N06, N08, N10, P01, P08, P10) | Which conformational differences affect catalytic geometry, interface contacts or pocket accessibility? | Compare compatible experimental structures and consider generated conformations from tools such as BioEmu if the relevant assembly and state are supported. Track provenance, ligation, construct and assembly. Report changes in catalytic geometry and pocket accessibility across states. Interpret generated conformations within the model's validated sampling and weighting semantics. Coordinate ensemble inference with LandscapeMT. [BioEmu](https://pubmed.ncbi.nlm.nih.gov/40638710/). |
| Molecular dynamics and information theory (N02, N05, N08, P06, P08) | How do conditions change correlations, flexibility and the behavior of the catalytic loop within TcTIM? | Prefer available trajectories with matching topology and known preparation and time semantics. For a proposed new study, define matched conditions, replicates and observables. Inspect contact persistence, loop motion, and information-based coupling with methods such as CARDS. Compare uncertainty across replicates and sampling windows. [CARDS](https://pmc.ncbi.nlm.nih.gov/articles/PMC5934993/). |
| Conformational landscapes and kinetics (N05, P03, P08) | Which conformational states, relative free energies, populations and transitions change between conditions? | Define state observables with LandscapeMT. Evaluate whether enhanced sampling is needed to explore rare states and record the bias and weighting assumptions. Estimate populations and free energies with justified sampling or weights. Fit a kinetic model, such as a Markov state model, only with time-resolved data that support its assumptions. Check convergence and model sensitivity. |
| Thermodynamic coupling and functional response (N01, N08, P02, P03) | How strongly does an intervention change affinity, catalytic activity or cooperativity, and in which direction? | Specify the probe, occupancy, reference state and endpoint. Quantify linked binding with a thermodynamic cycle using measurements or qualified binding free energies from BindingMT. Fit functional or occupancy models such as MWC where the measurements identify their parameters. Retain method-derived coupling scores, such as AlloSigMA 2 values, with their own definitions. Report the sign and uncertainty for each endpoint. [Thermodynamic coupling](https://pmc.ncbi.nlm.nih.gov/articles/PMC5156960/), [AlloSigMA 2](https://doi.org/10.1093/nar/gkaa338). |
| Assembly and association (N12, P09) | Does an intervention change within-dimer behavior, dimer abundance, or both? | Compare published association, oligomeric-state and activity evidence under matched conditions. If compatible data are available, evaluate interface contacts and relative association independently of catalytic response. Use the extracted chains to diagnose model sensitivity and separately document evidence for solution assembly. |
| Mutational evidence and epistasis (N13, P04) | How do reported variants or combinations affect the proposed coupling? | Map published measurements to the structural reference and compare their effects on activity, folding, abundance and association as the evidence allows. Where compatible single and combined variant data exist, test a defined epistasis model. MoCHI is a candidate when suitable mutational measurements are available. [MoCHI](https://doi.org/10.1186/s13059-024-03444-y). |

### Experimental evidence and design applications

- **Experiments that discriminate mechanisms (N05, P06, P07).** Pair functional
  activity and binding evidence with assembly or stability observations for
  the same intervention and conditions. Use available structures or solution
  measurements, such as NMR or hydrogen–deuterium exchange mass spectrometry,
  to assess the predicted changes of the catalytic region.
  If evidence remains ambiguous, propose the measurement that would best
  discriminate the competing explanations and state its expected observable.
- **Conformation selectivity and intervention design (N09–N11, P05, P09, P10).**
  Use supported sites and states to assess whether TcTIM can illustrate a
  conformation-selective, bifunctional, pharmacophore or peptide design question.
  Define the intended functional effect, the competing states or homologs and
  the available evidence for simultaneous engagement or selectivity. Compare
  reported intervention types in their respective experimental contexts. Where
  the case supports generating ligand or peptide candidates, define what
  evidence would test the predicted state preference and functional effect.
  Route general design and binding operations to their providers.
  [Component responsibilities](../COMPONENT_RESPONSIBILITIES.md).

## Comparison criteria

1. **Fix the reference and measurements before inspecting predictions.** Define
   how the literature-supported region is mapped and what counts as recovery.
   For site ranking, record the rank of the first matching site, whether it is
   among the first *k*, and overlap on mapped residues. Use a geometry-based
   ranking as a baseline and choose *k* and the matching criterion before
   comparing methods. Include matched comparison pockets and measured neutral
   controls when available. Keep cases without reference evidence unresolved.
2. **Compare equivalent inputs.** Use a common pocket set when testing ranking
   alone. Evaluate pocket generation plus ranking as a separate experiment when
   tools use their own candidate sets. Preserve the biological assembly, paired
   chain maps and actual server or local input. Record cases the tool cannot
   analyze and why.
3. **Interpret each output at its resolution.** Geometry describes potential
   access. PRS and ESSA report mechanical response and shifts of collective
   modes. Contact paths and correlations suggest communication hypotheses.
   Functional direction requires a declared intervention, endpoint and
   comparison with supporting evidence. Record agreements and discrepancies by
   observable, including alternative explanations and uncertainty.
4. **Preserve provenance and cost.** Record inputs, selections, residue identity
   maps, output units or dimensionless score definitions, tool and model
   versions, settings, execution route, runtime and resource requirements. For
   an integration candidate, verify the public provider operation and review the
   separate code, data, model and service rights. N07 calls for permissive terms
   for the intended early integration. Use the suite's execution policy for
   material simulation, sampling or inference workloads.
   [Scientific scope](../SCIENTIFIC_SCOPE.md#applicable-scientific-and-ecosystem-obligations),
   [Resource-aware execution](../../MOLSYSSUITE_GUIDE.md#resource-aware-execution).

## Proposed study sequence

1. **Map the reference system and the evidence.** Record the dimer, chain
   controls and candidate ligand-bound or alternative structures. Establish which
   sites, assay effects, conditions and trajectories can be traced to primary
   sources and reused. Set the first comparison criteria with those inputs.
2. **Compare approaches that use the available structure.** Start with the
   fixed-pocket elastic and detector comparison described above. Compare
   contact-based hypotheses and a learned site ranking as their input contracts
   allow. Sequence analysis can proceed when an adequate homolog alignment is
   available.
3. **Select data-supported mechanism comparisons.** Use comparable structural
   states or trajectories to test structural and dynamic hypotheses. Pursue
   quantitative population, kinetic, thermodynamic, assembly and mutational
   analyses where their required data and controls are available. For gaps,
   identify which input or observation would make the next analysis informative.
4. **Record validation evidence for the exercised tools.** For each studied
   question, record the useful output, reliability, validated input scope,
   dependencies and cost. Relate these observations to the tool's contract.
   Evaluate generalization on additional cases with independent evidence before
   making performance claims beyond 1TCD.
   [First scientific workflow](../archive/first_scientific_workflow.md),
   [Open design questions](../DESIGN_QUESTIONS.md).
