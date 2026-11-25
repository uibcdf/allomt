# 1TCD allostery study plan

The study uses triosephosphate isomerase from *Trypanosoma cruzi* (TcTIM) to
compare what different approaches can tell us about allosteric sites,
communication between regions, and effects on enzyme function. Diego requested
this plan before extending the elastic-network work. The existing exploratory
runs supply baselines for the comparison. The results will inform the selection
of a first bounded scientific implementation.
[Design issue](https://git.uibcdf.org/MolI/allomt/issues/3),
[First implementation issue](https://git.uibcdf.org/MolI/allomt/issues/2),
[R04 design discussion](../DESIGN_DISCUSSION.md#r04--tool-catalogue-and-exploratory-comparison-2026-11-23),
[Pilot observations](../pending_proposals/first_scientific_workflow.md#pilot-observations-2026-11-23).

## Study status

The study is paused as of 2026-11-24. It will resume when ElastNetMT delivers
the requested public elastic-network operations and reports the handoff. The
provider request includes a worked example with TopoMT pockets and the 1TCD
dimer and isolated-chain controls.
[ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)

### Resuming the study

1. After ElastNetMT confirms delivery on the issue, verify the supported
   operations using its 1TCD example. Use a fixed TopoMT pocket set and compare
   the biological dimer A+B with the extracted chains A and B. Record the
   delivered interfaces and compare like-for-like outputs with the exploratory
   baseline. [Pilot inputs and observations](../pending_proposals/first_scientific_workflow.md#pilot-observations-2026-11-23)
2. Map the literature-supported reference region to the dimer and set the
   recovery and ranking criteria before inspecting predictions. Continue the
   study and use the evidence to discuss the first bounded implementation.
   [Comparison criteria](#comparison-criteria) · [AlloMT #2](https://git.uibcdf.org/MolI/allomt/issues/2)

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
- Use the published study of the interface inhibitor bt10 to define a
  retrospective region once the residue correspondence is established. The study
  used docked starting poses for its ligand-bound simulations. If the pose is
  the basis for localization, use it to assess recovery of a published hypothesis.
  An experimentally localized site can support independent validation.
  A separate study reports inhibition and an altered interface structure for a
  different intervention. Preserve each study's molecular state, intervention,
  assay conditions, endpoints and evidence. [Kurkcuoglu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4576151/),
  [Olivares-Illana et al.](https://doi.org/10.1371/journal.pntd.0000001).
- The exploratory pilot already produced GNM and ANM results, PRS matrices,
  ESSA residue scores and TopoMT pocket counts for A+B, A and B. Use the recorded
  versions and settings when comparing with those observations. The B-factor
  comparison uses the dimer crystal as its reference. A site-recovery comparison
  requires an independently mapped site reference.
  [Pilot results and provenance](../pending_proposals/first_scientific_workflow.md#pilot-observations-2026-11-23).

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
| Elastic-network models (N01, N02, N04, P08) | Which perturbations affect motion or response within a chain or across the interface? | Use GNM and ANM as fluctuation and mode baselines. Study PRS response profiles and ESSA residue rankings on matched selections. APOP is a candidate for ranking pockets by their effect on modes and their local hydrophobicity. Compare dimer and isolated-chain sensitivity. Coordinate reusable numerics with ElastNetMT. |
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
2. **Compare approaches that use the available structure.** Use existing
   elastic and geometric pilot results as starting measurements. Compare
   geometry, elastic ranks, contact-based hypotheses and a learned site ranking
   as their input contracts allow. Sequence analysis can proceed when an
   adequate homolog alignment is available.
3. **Select data-supported mechanism comparisons.** Use comparable structural
   states or trajectories to test structural and dynamic hypotheses. Pursue
   quantitative population, kinetic, thermodynamic, assembly and mutational
   analyses where their required data and controls are available. For gaps,
   identify which input or observation would make the next analysis informative.
4. **Choose a bounded implementation from the evidence.** For each studied
   question, record the useful output, reliability, validated input scope,
   dependencies and cost. Use these results to compare candidate deliverables
   under #2 with testable success criteria. Evaluate generalization on additional
   cases with independent evidence before making performance claims beyond 1TCD.
   [First scientific workflow](../pending_proposals/first_scientific_workflow.md),
   [Open design questions](../DESIGN_QUESTIONS.md).
