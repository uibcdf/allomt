# Crediting the methods a calculation used

[AlloMT #59](archive/method_credit.md) introduced the recorder.
The [historical review](archive/historical_credit.md) and
[reporter comparison](reporter_dependence.md) extend its coverage.
Each result carries a detached `attribution` dictionary. It contains the
bibliography even in a Python environment without Ackredit. Credit for a
method describes the part used. It does not certify the model or transfer
authorship of AlloMT's additional comparisons to the cited authors.

## Export a bibliography

From the checkout, run the [example](../examples/cite_methods.py) to
inspect per-result JSON with only the standard library. The second command
requires Ackredit and exports the combined bibliography.

```bash
PYTHONPATH=src python -B -S examples/cite_methods.py
PYTHONPATH=src python -B examples/cite_methods.py --bibtex --aurora
```

The controls cite three works. Adding the Aurora A kinetics replay cites
two further studies. The kinetic comparison and the subsequent prediction
use the same references. The combined BibTeX lists each work once.

In an application, enable `allomt.attribution()` around the calculations
to include in an existing Ackredit session. Here the application creates
the session. An independent calculation can reuse the same references.

```python
import ackredit
import allomt

context = allomt.BindingCycleContext(
    "receptor", "buffer", allomt.ThermodynamicQuantity(300, "K"), "1 mol/L"
)
states = [
    allomt.EnsembleBindingState("A", "left", 0.75, 1, 1, "control"),
    allomt.EnsembleBindingState("B", "right", 0.25, 9, 3, "control"),
]
with ackredit.session("comparison"), allomt.attribution():
    result = allomt.predict_ensemble_linkage(
        context, modulator="M", probe="P", states=states
    )
    assert result.attribution["status"] == "recorded"
    bibliography = ackredit.get_attribution().report("bibtex")

saved = result.attribution["ackredit"]
single = ackredit.Attribution.from_dict(saved)
assert "10.1073/pnas.1120519109" in single.report("bibtex")
```

Keep the result's `attribution` together with the scientific data. When
saving with `dataclasses.asdict` this field is included. A later process
can read the saved JSON and use `ackredit.Attribution.from_dict` on the
`ackredit` field. Reading does not register or credit a calculation again.

## Which references appear

[R22](measurement_value.md) preserves Lindley's credit for evaluated
experiment information and uses Efron's bootstrap on paired date-averaged
losses only when more than one independent block is sampled. The LacI
application credits the original data and Good's logarithmic score. Nuclear
grid analysis credits the executed complete-linkage stage from Boulton et al.
Blending calibrated probabilities and intersecting two-state activity regions
do not execute new literature methods. [Execution branches](../tests/test_measurement_value.py)

[R21](paired_evidence.md) records Boulton et al. (2014) for executed
separate-nucleus complete-linkage cuts and their shared cluster memberships.
The paired calibration captures Johnson's additive categorical prediction
in each fitted pair/class table when the prior mass is positive. The enclosing
operation preserves those child records. Conditional coverage reads the scores
without rescoring. The LacI example separately records the original data,
Lindley's planning criterion and the two proper scores. The assembly interval
intersection uses supplied contrasts and an algebraic constraint.
[Execution branches](../tests/test_paired_evidence.py)

[R20](evidence_calibration.md) records Boulton et al. (2014) for executed
complete-linkage cuts, Johnson (1932) for positive symmetric pseudocount
forecasts and Good (1952) with Brier (1950) for executed probability scores.
Empirical frequencies with zero pseudocount earn no smoothing credit.
Reclustering consumes existing correlations and retains correlation credit in
the input record. The assembly compatibility check derives interval distances
from the supplied bounds. PKA and LacI dataset credit belongs to the example
scopes. DHFR preserves the underlying provider and graph credit when applying
the uniform-cost control. [Branch tests](../tests/test_evidence_calibration.py)

The [R19 methods](nmr_functional_validation.md) extend Selvaratnam et al. (2011)
to the executed CHESCA SVD and condition-correlation stages. Paired CHESPA means
reuse Selvaratnam et al. (2012), with Efron (1979) only when blocks are resampled.
Sign reversals credit Weinreich, Watson and Chao (2005), DOI
`10.1111/j.0014-3820.2005.tb01768.x`. Exact forecast partition credits Murphy
(1973), DOI `10.1175/1520-0450(1973)012<0595:ANVPOT>2.0.CO;2`.
Reading a plan's conditional posterior earns no new information-gain citation;
partitioning an already computed Brier assessment does not execute scoring again.
Paired route masks reuse Sethi's contact/correlation costs and record NetworkX,
without claiming WISP enumeration or mutation epistasis. NumPy is credited only
when its SVD runs. Missing/zero-variance branches preserve nonexecution.

PKA records the Minnesota deposit and Olivieri's paper as data, with corrected
author identities; none of its MATLAB scripts is executed or credited as software.
DHFR captures actual ElastNetMT GNM attribution, MolSysMT geometry and the PDB
source separately. The GRB2 observation-only citation branch corrects an inherited
example error: observed cycles previously reused evaluation credit that also
claimed Spearman/SciPy without executing rank association. Both cycle examples now
use data-only source credit; their executed cycle/sign methods retain their own
citations. Real-session exclusion tests guard this correction in
`tests/test_nmr_functional_validation.py`.

The [R17 operations](sequential_validation.md) add Savage (1951) for minimax
regret and Boulton et al. (2020) for transition-only substituent nonadditivity.
Paired functional resampling reuses Efron; direct-response cycles reuse Poelwijk;
lineage conditioning reuses Cover/Thomas and, when enabled, Morcos weighting;
two-ligand population linkage retains Motlagh/Hilser. Empty decision sets,
single-block non-resampling and missing epistasis do not claim those criteria.
The observation and CARDS eligibility operations reuse previously calculated
results without claiming to have executed their underlying methods again.

GRB2 records Faure's measurements as data and never executes MoCHI. HCN4 records
the original supplement/calibration separately from its executed Eq. 3 forecast.
The pentalanine replay records its hash-pinned dataset, MolSysMT geometry,
PyUnitWizard units and NumPy arrays separately from CARDS methods. New tests
exercise actual Ackredit sessions, repeated references, detached BibTeX and
exclusion of unrelated methods.

The [mechanism measurement planner](predictive_planning.md#discriminating-the-next-measurement)
credits [Lindley (1956)](https://doi.org/10.1214/aoms/1177728069) for expected
information gain, including the uninformative experiment control. It does
not credit a molecular dataset for supplied analytical likelihoods.
The target-evidence operation credits only supplied bibliographies of
source-verified nonsynthetic claims. Neither operation inherits the other's
references. Tests exercise repeated captures and detached-reader export.

The [GRB2 and LacI examples](predictive_planning.md) distinguish original
measurements, existing current/path/sequence methods, date resampling and
executed provider software. GRB2 never credits MoCHI as executed software:
it reads the authors' saved input measurements. Its prediction and evaluation
modes keep their bibliographies separate.

The [independent validation replays](independent_validation.md#inputs-and-replay)
exercise target acquisition, paired date resampling, a second Hsp90
preparation, PDZ2 dihedrals and amide shifts, GCK alignments and structural
rankings. Forecast-only runs omit held-out source and scoring credits.
The scored GCK case records the alignment, sequence information, data and
rank association separately. The site comparisons record the executed
pocket and mechanical score branches through the provider sessions.

| Calculation | Scientific criterion credited |
| --- | --- |
| [Ensemble linkage](ensemble_linkage.md) | [Motlagh and Hilser (2012)](https://doi.org/10.1073/pnas.1120519109) for ligand-dependent reweighting of an ensemble. AlloMT uses supplied factors and conditional independence, without reconstructing the paper's domain model. |
| [Ensemble linkage sensitivity](ensemble_linkage_sensitivity.md) | The same ligand-dependent reweighting criterion from [Motlagh and Hilser (2012)](https://doi.org/10.1073/pnas.1120519109). The comparison along a supplied population segment is a local derivation. |
| [Reporter fluctuations](reporter_fluctuations.md) | [Shapley (1953)](https://doi.org/10.1515/9781400881970-018) for averaging marginal contributions over replacement orders. AlloMT applies the rule to total variance. |
| [Reporter dependence](reporter_dependence.md) | [Cover and Thomas (2005)](https://doi.org/10.1002/047174882X.ch2) for mutual and conditional mutual information. [Winkler and colleagues (2015)](https://doi.org/10.1016/j.neuroimage.2015.05.092) for restricted block permutations only when a test executes. The matching and standardization rules are local. |
| [Two-state exchange](two_state_exchange.md) and `compare_at_time` | [Chemistry LibreTexts 28.6](https://chem.libretexts.org/Bookshelves/Physical_and_Theoretical_Chemistry_Textbook_Maps/Physical_Chemistry_%28LibreTexts%29/28%3A_Chemical_Kinetics_I_-_Rate_Laws/28.06%3A_The_Rate_Constants_of_a_Reversible_Reaction_Can_Be_Determined_Using_Relaxation_Techniques) for first-order reversible relaxation. Tuckerman and Lower are the listed contributors. |
| [Thermodynamic cycle](thermodynamic_coupling.md) | [Fenton (2008)](https://doi.org/10.1016/j.tibs.2008.05.009) for evaluating linkage across four complexes. |
| [Three-site linkage](three_site_linkage.md) | Both operations credit [Kaihnsa et al. (2020)](https://doi.org/10.1007/s00285-020-01540-8) for the factorization and inversion of microstate weights. Only `assess_three_site_linkage` adds [Fenton (2008)](https://doi.org/10.1016/j.tibs.2008.05.009) for the conditional four-state cycles. |
| [Communication routes](../src/allomt/communication.py) | [Sethi and colleagues (2009)](https://doi.org/10.1073/pnas.0810961106) for contact networks weighted by correlation. Requests for multiple paths also credit [Van Wart and colleagues (2014)](https://doi.org/10.1021/ct4008603) for considering alternative routes. |
| [Communication flow](communication_flow.md) | [Botello-Smith and Luo (2019)](https://doi.org/10.1021/acs.jctc.8b01197) for absolute contact correlations as conductances and, for a connected pair, the edge currents in Eq. 2. |

The route operation uses the supplied graph backend. When NetworkX performs
the search its version is recorded as `executed_software`. WISP's paper
describes a scientific criterion. Its implementation is never invoked here.

Run `PYTHONPATH=src python -B examples/check_communication_flow.py --bibtex`
to compare route and flow credit in one session. Flow records NetworkX
for connectivity and NumPy only for an executed solve. The synthetic
control uses no external data. The [tests](../tests/test_communication_flow.py)
check that each result retains only its own criteria and software, including
the case where the target is unreachable.

The [DL121 DHFR case](dhfr_communication.md) records 1RX2 geometry,
executed software, GNM, path and current criteria. Running the growth
evaluation adds [Figure 3 source data 1](https://cdn.elifesciences.org/articles/68346/elife-68346-fig3-data1-v2.csv)
and credits [McCormick et al. (2021)](https://doi.org/10.7554/eLife.68346)
for the light–dark growth contrast. The structure screen uses neither
of those experimental records. The [linkage sampling case](linkage_sampling.md)
uses the existing ensemble reweighting credit for its synthetic forecasts.

The [five follow-up cases](milestone_validation.md) document new
application bibliographies. PKLR records its structural template,
ElastNetMT and the executed graph criteria separately from the
original assay and PYK-SubstitutionOME data. The Hsp90 holdout records
the relaxation criterion and the acquired traces. The Sabueso replay
inherits the provider's original source metadata and its distinct
offline execution trace. The family comparison reuses archived scores
without attributing a new execution of the ranking algorithms.

Run `PYTHONPATH=src python -B examples/compare_three_site_linkage.py --bibtex`
for the two thermodynamic references. The prediction sets the three-site
term to one in the factorization of Example 2.3. Neither operation fits
a binding polynomial or optimizes its minimal interaction. The controls
are synthetic and carry no experimental data credit.
`PYTHONPATH=src python -B examples/check_communication_routes.py --bibtex`
records both route criteria and NetworkX. The [shared-session test](../tests/test_three_site_linkage.py)
checks that each result retains only its own references.

The [sampling study](reporter_sampling.md) uses the same reporter
criteria. Run `PYTHONPATH=src python -B examples/check_reporter_sampling.py --bibtex`
to export both references. The offline JSON groups original method
records by reference set and recording status, retaining one example
and the comparison count for each group.

## Homotropic binding and energetic contrasts

The [CAP and PDZ3 replay](cooperativity_energetics.md#reproduce-the-comparisons)
credits Adair for the evaluated occupancy polynomial and the linkage
reference for matched affinity ratios. Unresolved population odds carry
no criterion credit. The replay separately earns the studies that supplied
the CAP and PDZ3 observations and the source of the phosphorylation
entropy sign correction.

## Ligand binding kinetics

The [kinetic evidence tutorial](binding_kinetic_evidence.md) credits
elementary rate interpretation, the executed log-rate cycle and
two-state relaxation separately. The PDZ3 workbook analysis records
the experimental rates as data. The PSG and M2 checks record their
own sources. The constructed delay case earns experiment-choice
credit through the planner. Missing rate terms and unused branches
retain their separate attribution scope.

## CARDS method credit

[CARDS](cards.md) credits [Singh and Bowman (2017)](https://doi.org/10.1021/acs.jctc.6b01181)
and [Buchete and Hummer (2008)](https://doi.org/10.1021/jp0761665)
for the method and transition-based core assignment. A complete exchange
interval adds [Jung, Garrahan and Chandler (2005)](https://doi.org/10.1063/1.2001629)
for the persistence and exchange statistics. Calculating mutual information
on any supported pair adds [Cover and Thomas (2005)](https://doi.org/10.1002/047174882X.ch2).
Run `PYTHONPATH=src python -B examples/compare_cards.py --bibtex` for the
combined method bibliography. AlloMT implements the published equations
directly. The peptide example identifies the geometry provider and input
in its trajectory provenance.

[CARDS sampling](cards_sampling.md) records the same executed criteria
for the requested pair. An enumerated permutation adds
[Winkler and colleagues (2015)](https://doi.org/10.1016/j.neuroimage.2015.05.092)
for whole-block exchange. An enumerated bootstrap adds
[Efron (1979)](https://doi.org/10.1214/aos/1176344552) for resampling
with replacement. The [CARDS authors' procedure](https://sukritsingh.github.io/thesis/mainch2.html)
also resamples trajectories. AlloMT enumerates the empirical distribution
for a prespecified dihedral pair and refits the regimes in each draw.
The specific exchange test, coverage rules and limits are local choices.
Skipped branches earn no resampling citation. An incomplete enumeration
summary retains credit for the calculations performed.
Run `PYTHONPATH=src python -B examples/check_cards_sampling.py --bibtex`.

## Sequence covariation

[Site coevolution](site_coevolution.md) credits
[Cover and Thomas](https://doi.org/10.1002/047174882X.ch2) for entropy
and information on complete columns. When enabled and evaluated,
sequence weighting credits [Morcos and colleagues](https://doi.org/10.1073/pnas.1111471108)
for the identity neighborhood rule only. Calculating the average product
correction for any requested pair adds [Dunn, Wahl and Gloor](https://doi.org/10.1093/bioinformatics/btm604).
The control alignment is synthetic. The [violin review](research/violin_model.md)
provides context and earns no runtime citation in this calculation.
Run `PYTHONPATH=src python -B examples/compare_site_coevolution.py --bibtex`.

## Dynamic communities

[Violin comparisons](violin_communities.md) credit
[Madan and colleagues](https://doi.org/10.1063/5.0138175) for the community
interpretation and record the executed NetworkX version. Explicit backbone
and side-chain pairs add [McClendon and colleagues](https://doi.org/10.1073/pnas.1418402111)
for their representation. With physical edges, the split hierarchy uses
[Girvan and Newman](https://doi.org/10.1073/pnas.122653799),
[Brandes](https://doi.org/10.1016/j.socnet.2007.11.001) and
[Newman and Girvan](https://doi.org/10.1103/PhysRevE.69.026113) for edge
removal, betweenness and modularity respectively. Eligible correlations
add [Sethi and colleagues](https://doi.org/10.1073/pnas.0810961106) for
path lengths and [Newman](https://doi.org/10.1103/PhysRevE.70.056131)
for weighted modularity. Integer lengths, tie order and the comparison
of reachable pairs are AlloMT conventions.

Run `PYTHONPATH=src python -B examples/compare_violin_communities.py --bibtex`.
Adding `--villin "$ALLOMT_VILLIN_H5"` includes the provider's GNM record
in the workflow. The AlloMT result keeps its own method references.

## Community consensus

When [assessing violin consensus](violin_consensus.md) on at least
one atom pair, the pairwise index credits [Monti, Tamayo, Mesirov and
Golub (2003), section 3.2](https://www.cs.utexas.edu/~ml/biodm/papers/MLJ-biodm2.pdf#page=6).
The network coassignment matrix credits [Lancichinetti and Fortunato
(2012)](https://doi.org/10.1038/srep00336). The source studies also
cover resampling or clustering of the consensus matrix. AlloMT uses the
matrix definitions only. Reachability, crossed comparisons and unanimous
cores are local choices. A one-node panel evaluates no off-diagonal pairs.

Existing maps keep their original records. Reading them earns no
new graph software or GNM credit. The [example](../examples/assess_violin_consensus.py)
builds the inputs and assesses consensus in a shared application session.
Run `PYTHONPATH=src python -B examples/assess_violin_consensus.py --bibtex`
and add `--villin "$ALLOMT_VILLIN_H5"` for the GNM calculation.

## Conformer cases

The [conformer replay](conformer_stiffness.md) records the intervention
below in both scans. The fixed-pair branch uses the public ElastNetMT
correlations and skips graph analysis. Only the community cases credit
NetworkX, the graph criteria and the consensus methods. The application
adds MolSysMT and the case inputs to the shared session after a successful
replay. Use `--bibtex FILE` to write the bibliography next to the CSV.

- Villin uses a MolSysMT simulation identified by its input hash.
- Trp-cage uses the [1L2Y deposition](https://doi.org/10.2210/pdb1L2Y/pdb).
- PDZ2 uses [7QCX](https://doi.org/10.2210/pdb7QCX/pdb) and
  [7QCY](https://doi.org/10.2210/pdb7QCY/pdb). The authors of the PDB
  records and the primary article differ. [Ashkinadze et al.](https://doi.org/10.1038/s41467-022-33687-x)
  motivate the two lysine reporters. [Schneider and Antes](https://doi.org/10.1371/journal.pone.0265194)
  identify the first β strand containing Val9. These papers supply the
  site choices. The replay does not execute PDBcor or SenseNet, or load
  the PDZ2 simulation dataset.

## PDZ2 trajectories

The [sampling example](pdz2_sampling.md#full-trajectory-replay) credits
[Schneider's trajectories](https://doi.org/10.5061/dryad.3r2280gf2),
[7QCX](https://doi.org/10.2210/pdb7QCX/pdb) for the sequence,
[Ashkinadze et al.](https://doi.org/10.1038/s41467-022-33687-x) for the
reporters and [Schneider and Antes](https://doi.org/10.1371/journal.pone.0265194)
for the simulation protocol. These are four `data_source` uses. The
block and omission comparisons are descriptive choices in this example.
It executes no SenseNet, GNM, spring intervention or landscape estimator.

Use `measure --bibtex FILE` for the recorded bibliography. The application
records the versions of MolSysMT, OpenMM, netCDF4, PyUnitWizard and NumPy
as `executed_software`. OpenMM reads the topology through MolSysMT.
The [shared records](../examples/_conformer_sources.py) use the
[MolSysMT](https://doi.org/10.5281/zenodo.1298752) and
[PyUnitWizard](https://doi.org/10.5281/zenodo.8092688) software DOIs.
The [tests](../tests/test_pdz2_sampling.py) check joint registration
with the conformer workflow. Reading the block table in `summarize`
does not repeat the coordinate measurements or earn their credit.

## PDZ2 motion networks

[`build_motion_network`](pdz2_motion.md#build-a-motion-network) credits
[Ichiye and Karplus (1991)](https://doi.org/10.1002/prot.340110305)
for the normalized dot product of atomic displacements. The operation
records this criterion once in a shared Ackredit bibliography even for
repeated calls. Equal run weighting and the contact fraction threshold
are analysis choices. Supplying a correlation matrix to a graph analysis
does not rerun the displacement calculation.

The [measurement](../examples/measure_pdz2_motion.py) extends the four
data uses and five software records of the sampling example. It uses
7QCX for superposition, computes principal components
([Pearson](https://doi.org/10.1080/14786440109462720)) and adds the
[local stiffness](#local-stiffness) criterion, ElastNetMT and its GNM
reference. The CPU path of MolSysMT's `least_rmsd_fit` uses a quaternion
eigenproblem ([Horn](https://doi.org/10.1364/JOSAA.4.000629) and
[Kearsley](https://doi.org/10.1107/S0108767388010128)). The public
docstring names Kabsch. [MolSysMT #815](https://git.uibcdf.org/MolI/molsysmt/issues/815)
tracks the discrepancy. Recheck the solver when changing provider
versions or backends.

The [community replay](../examples/compare_pdz2_motion.py) credits the
SHA-256 identity of its edge table, the [community](#dynamic-communities)
and [consensus](#community-consensus) methods and NetworkX. It reads no trajectory
and executes no GNM. Use both [replay commands](pdz2_motion.md#reproduce)
with `--bibtex` for the two stages of this study. The
[tests](../tests/test_pdz2_motion.py) check the 16 records in
`measure.bib` and the 10 in `communities.bib`, including branch exclusions.

## PDZ2 holdout

The [withheld-run study](pdz2_holdout.md#reproduce) reuses the two
branches above. [Measuring the subsets](../examples/measure_pdz2_holdout.py)
uses the same data, displacement, fitting, PCA and perturbation
references as #71. The [graph replay](../examples/compare_pdz2_holdout.py)
credits the SHA-256 digest of the new subset table, the community and
consensus methods and NetworkX. The tested bibliographies contain
16 and 10 distinct records respectively.

The odd/even split, matching limits and definition of a repeated
change are AlloMT study choices. Reading `ViolinConsensus.replication`
and [summarizing the tables](../examples/summarize_pdz2_holdout.py)
add no new method or executed provider. The [consensus tests](../tests/test_violin_consensus.py)
and [molecular controls](../tests/test_pdz2_holdout.py) check these
distinctions.

## Pair variation

[`compare_pair_variation`](pdz2_contrast.md#reading-the-result) records
[Walther et al. (2016), Eq. 8](https://doi.org/10.1016/j.neuroimage.2015.12.012)
for the product of split contrasts and
[Diedrichsen et al. (2021), Eq. 5](https://doi.org/10.51628/001c.27664)
for the squared Euclidean estimate normalized by the number of
features. AlloMT uses atom pairs as features, retains both assignments
of the peptide samples and averages the estimates. The operation
performs no whitening or covariance weighting. The
[analytical controls](../tests/test_pair_variation.py) check offline
metadata, failed comparisons and deduplication in a shared session.

The [PDZ2 replay](pdz2_contrast.md#reproduce) keeps three bibliographies.

| File | Distinct records | Scope |
| --- | ---: | --- |
| `motion.bib` | 13 | [Coordinate and displacement work](#pdz2-motion-networks) with the original data, fit, PCA and executed software. No stiffness scan. |
| `partitions.bib` | 8 | SHA-256 of the signed samples, six [community methods](#dynamic-communities) and NetworkX. No consensus analysis. |
| `contrast.bib` | 6 | Both distance references and the SHA-256 identities of four input tables from #71, #72 and #74. No coordinate or graph calculation. |

The [replay tests](../tests/test_pdz2_contrast.py) check method and
software exclusions at each step. Split choices, frozen masks and
enumeration of the lysine comparisons are local study decisions.

## Local stiffness

[Single-residue stiffness scans](violin_stiffness.md) credit
[Rodgers and colleagues (2013)](https://doi.org/10.1371/journal.pbio.1001651)
for varying the weights of springs incident on a selected residue.
The GNM community response and outside-pair comparisons are AlloMT
choices. The scan records the actual ElastNetMT version as executed
software for its public GaussianNetworkModel. Each evaluation keeps
the provider's own attribution for the all-mode correlation calculation.
The synthetic test provider earns no ElastNetMT credit.

The [example](../examples/scan_violin_stiffness.py) uses a shared
application session with both clients enabled. The provider contributes
the GNM reference. The graph and consensus steps contribute their own
methods and NetworkX. The fixture is identified by its source, frame
and digest. No measurement DOI is inferred from the method paper.
Use `--bibtex` to inspect the combined references.

## Criteria in earlier operations

| Operation | Scope of credit |
| --- | --- |
| `evaluate_site_recovery` | [Jaccard (1901)](https://doi.org/10.5169/seals-266450) for the intersection divided by the union of residue groups. The [interface requirement](interface_site_recovery.md) is a separate AlloMT filter. |
| `combine_site_ranks` | [Borda's positional scoring](https://probabilityandfinance.com/pulskamp/Borda/voting.pdf) for equal steps between ranks. For a strict order of N candidates, summing N − rank reverses the ordering of the rank sums. The shared cohort and competition ties are local conventions. |
| `assess_mutation_epistasis` | [Poelwijk, Krishna and Ranganathan (2016)](https://doi.org/10.1371/journal.pcbi.1004771) for pairwise nonadditivity relative to a fixed background. AlloMT uses the declared phenotype scale. |
| `assess_mutation_rescue` | The same pairwise criterion is credited only when the epistasis term is available. The [rescue decision](mutation_rescue.md) uses its own direct contrasts and tolerances. |

## Data sources

A `data_source` use requires a recognized DOI or DOI URL as the first field
of the original provenance, separated from locators by ` | `. The curated
kinetic records cite Gilburt and colleagues in [2017](https://doi.org/10.1002/anie.201704654)
and [2019](https://doi.org/10.1039/C8SC03669A). The equilibrium replays
cite [Ruff and colleagues (2018)](https://doi.org/10.7554/eLife.32766)
for [Figure 2](https://doi.org/10.7554/eLife.32766.006) and
[Vuckovic and colleagues (2023)](https://doi.org/10.7554/eLife.83477)
for M4. The original observation retains its exact locator and derivation.
The [LacI replay](../examples/replay_laci_mutation_rescue.py) uses
[Chure and colleagues (2019)](https://doi.org/10.1073/pnas.1907869116).
Its two masked controls retain the data source while the full cycles also
credit the epistasis calculation. Direct `compare_state_populations` and
`compare_state_kinetics` calls with recognized Gilburt sources credit the
measurements alone. Supplying those rates to the relaxation model earns
a separate method citation. Unknown sources remain in the input provenance.
No text mining or network lookup fills gaps.

## Read the recording status

- `offline` means that the calculation retained its references locally.
- `recorded` adds the portable `ackredit.attribution@1` capture from
  Ackredit. The application controls sessions and exports.
- `unavailable` means recording was requested and Ackredit was absent.
- `failed` preserves the completed result and reports `ALLOMT-W001`.
  An interrupted recording can leave partial credit in an outer session.
  Inspect individual statuses before relying on the combined bibliography.

`version` is the original AlloMT distribution metadata value or null if
unavailable. An editable installation may describe a different revision
from the source on `PYTHONPATH`. Keep the source commit separately for
reproducible work. The portable capture also records the Ackredit version.
Offline and captured records are independent of result equality and hashing.

## Adding a literature method

The [R18 methods](nmr_model_discrimination.md) register original CHESPA
(Selvaratnam et al., 2012), the implemented CHESCA correlation/single-linkage
stage (Selvaratnam et al., 2011) and multiclass probability scoring (Brier, 1950).
They reuse Boulton et al. (2020) for the observed state nonadditivity diagnosis,
Lindley (1956) for two-step information, and Poelwijk et al. (2016)/Efron (1979)
for computed epistasis/resampled complete blocks. Unresolved NMR rows earn no
method citation when no calculation is possible; a single cycle earns epistasis
but no bootstrap citation. Assembly contrast bounds are a local conditional
optimization, with no invented literature attribution. Real-session isolation
and repeated-call controls are in `tests/test_nmr_model_discrimination.py`.

HCN4 records the primary table as data and the decomposition as a method.
The metadata-only LacI eligibility check records its source but does not claim
to execute an epistasis analysis. No original EPAC NMR dataset or external NMR
software was executed in these analytical cases. Provider/software attribution
remains separate from algorithm and data credit.

Verify the bibliography against the original work and identify the exact
criterion, data or software used. Add its offline record to
[the reference catalog](../src/allomt/_references.py) and use
[the recorder](../src/allomt/_ackredit.py) once at completion of that
operation. Include evaluated empty outcomes. Preserve existing provider
references when composing workflows. A cited background study, a library
import and a failed calculation earn no completion credit.

Test the selected branch, a branch that excludes it and the references
observed by a real enclosing capture. See [the credit tests](../tests/test_method_credit.py)
and [the client guide](../ACKREDIT_GUIDE.md). This source integration
does not add an installation requirement or establish coverage of older
operations outside the table.
