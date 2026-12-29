# What can AlloMT predict across mechanisms?

**27 December 2026 · [#54](https://git.uibcdf.org/MolI/allomt/issues/54) ·
[R15](DESIGN_DISCUSSION.md#r15--method-breadth-and-computing-cost-2026-12-27)**

For the later inventory, open defects and remaining work across N01–N13
and P01–P10, see the [29 December capability audit](CAPABILITY_AUDIT.md).

The next experiment should test whether a method can distinguish two
mechanisms that agree on one observable. Start with an equilibrium
population prediction. A control with equal populations and faster exchange
can then expose its blind spot. Defer another round of spring placement
on HiSiaP and SBD2.

**Follow-up.** [#55](ensemble_linkage.md) implements the first forecast
and the five controls. [#56](reporter_fluctuations.md) extends F to
state-dependent reporters and cancelling effects. [#58](two_state_exchange.md)
uses K to distinguish stationary population changes from relaxation and
tests how the initial preparation affects a finite-time contrast.
[#61](reporter_dependence.md) addresses a separate dependence question.
It tests a common state, reversal and composition with intact blocks.
[#62](reporter_sampling.md) quantifies how sparse sampling, state trapping
and independent pair counts affect that comparison.
[#63](cards.md) isolates structural, mixed and dynamic correlations
and checks whether a saved peptide trace can resolve these channels.
[#64](cards_sampling.md) tests whether synchrony depends on pairing
and estimates sampling spread on independent trajectory controls.
[#65](site_coevolution.md) compares aligned sequence positions with
explicit redundancy and lineage controls. [#66](violin_communities.md)
tests the [violin model](research/violin_model.md) with contact controls,
split residue representatives and two tie orders. The saved frame
measures sensitivity to a GNM cutoff. [#67](violin_consensus.md) keeps
matched changes when the two consensus matrices hide opposing directions.
The molecular replay separates cutoff and tie effects.
[#68](violin_stiffness.md) produces a shared community change with
opposite changes in the pair correlation under two local interventions.
[#69](conformer_stiffness.md) tests that observation on the other
villin frames and shows how equal sign counts in PDZ2 can conceal
reversals within individual models. [#70](pdz2_sampling.md) finds opposite
Cα distance shifts in the deposited NMR models and the simulations.
The NZ shift for crystal starts depends on one run.
[#71](pdz2_motion.md) finds a negative change in the mean signed
displacement correlation in both starting families, while a static
GNM reverses the NMR contrast at 7 Å. No unanimous community change
has the same direction in both families. [#72](pdz2_holdout.md)
withholds five runs per system. Only one weighted community change
recurs unanimously, with NMR starts and separate contact sets.
The relative strength of the Val9 effect depends on the cutoff even
against a geometry-matched control. [#74](pdz2_contrast.md) compares
the condition shift with within-condition variability. The shift
exceeds that baseline in all six signed comparisons and ten of 24
community comparisons across the same pairs. These dependent tests
cannot rank functional accuracy. [#75](three_site_linkage.md) holds
seven occupancy weights fixed and reverses a pair interaction by
varying the eighth. Two independent binding models mixed over
conformations can also produce an effective three-site term.
[Communication paths](communication_routes.md) require separate
evidence. In a four-node control, identical contact frequencies allow
both full support and zero support for a family of paths.
The inventory below preserves the earlier baseline.

## Evidence at the decision

At [2d45f36](https://git.uibcdf.org/MolI/allomt/src/commit/2d45f369c48fb4d15c91c8acdf83a3a4050dfff1/src/allomt)
all 56 exported functions occur in the [15 workflow rows](CAPABILITIES.md).
The 47 commits after `36ad333` left `src/allomt` unchanged. The last
12 covered [three reporters](remote_reporters.md), [all eligible pairs](remote_pairs.md),
[response projections](ligand_response.md) and [a stiffness control](trace_control.md)
on the same two proteins. Those studies establish limits on one measurement
and its controls. Counting variants or exported functions tells us little
about independent physical mechanisms.

Reproduce the baseline on that revision with `git rev-list --count 36ad333..2d45f36`,
`git diff --stat 36ad333..2d45f36 -- src/allomt` and the following inventory.

```python
import inspect
from pathlib import Path
import allomt

operations = sorted(
    name for name in allomt.__all__ if inspect.isfunction(getattr(allomt, name))
)
guide = Path("devguide/CAPABILITIES.md").read_text()
print(len(operations), [name for name in operations if f"`{name}`" not in guide])
```

## Questions, observables and gaps

This is a targeted reading alongside the [method survey](METHODS_AND_TOOLS.md)
and [research register](RESEARCH_REFERENCES.md). It covers representative
families. A paper motivates a test and carries no implication of package
adoption. Differentiate the physical origin of a change, the experiment
that detects it and the algorithm that estimates it. Several rows may
apply to one protein.

| Scientific question and reading | Implemented evidence at the baseline | Missing test or native work |
| --- | --- | --- |
| Which site mechanically influences a receiver? [PRS](https://pubmed.ncbi.nlm.nih.gov/21998559/) and [ESSA](https://pubmed.ncbi.nlm.nih.gov/32637054/) | Site assessment, spectral shifts, APOP adjustment, alignment and matched controls use provider responses. [Structural studies](COOKBOOK.md#structures-pockets-and-mechanical-routes) test localization and model sensitivity. | Compare remote response to a disconnected control and to other models on a shared observable. A matched pocket alone cannot predict a ligand's functional sign. |
| How does occupation redistribute equilibrium populations? [Ensemble allostery](https://pmc.ncbi.nlm.nih.gov/articles/PMC3306695/) and [statistical models](https://pmc.ncbi.nlm.nih.gov/articles/PMC9830738/) | [Population comparison](../src/allomt/state_population.py) subtracts two supplied fractions. State-selective site rankings use matched structures. [Response transfer](response_transfer_panel.md) predicts from another preparation. | Predict occupancy from reference fractions and state-specific binding preferences with the treated distribution hidden. Distinguish concerted, sequential and disordered ensembles where data permit. |
| Do two ligands bind cooperatively? [Binding identifiability](https://pmc.ncbi.nlm.nih.gov/articles/PMC5217090/) | [Binding cycles](thermodynamic_coupling.md) transform supplied conditional affinities or free energies and check reciprocal closure. | Predict linkage from the ensemble and compare with a separate binding cycle. Do not infer microscopic preferences from the same cycle used to score it. |
| Can fluctuations change without a mean shift? [CAP dynamics](https://pubmed.ncbi.nlm.nih.gov/16906160/) and [CARDS](https://pmc.ncbi.nlm.nih.gov/articles/PMC5934993/) | [Projected widths](mbp_covariance.md) test specific reporter models. Fixed-path comparisons accept correlations. | Test changes in conditional variance and structural disorder at fixed means. Compare independent blocks and a shuffled control. Width alone cannot establish a change in thermodynamic entropy. |
| Can kinetics change with an unchanged equilibrium distribution? [Kinetic cooperativity](https://pubmed.ncbi.nlm.nih.gov/26013420/) and [binding kinetics](https://pmc.ncbi.nlm.nih.gov/articles/PMC6406023/) | [Kinetic comparisons](../src/allomt/state_kinetics.py) take rates or dwell times supplied for two conditions. | Compare exchange, forward and reverse rates under the same population ratio. Require time-resolved data and qualified kinetic estimation before predicting a time scale. |
| Which routes carry a dependence? [WISP](https://pmc.ncbi.nlm.nih.gov/articles/PMC3958135/) | [Route search](../src/allomt/communication.py) enumerates loopless alternatives with contact and correlation costs. Ensemble workflows score mapped routes and accessibility in the same frames. | Test conditional dependence against common drivers, temporal correlation and masked alternatives. Causal interpretation needs an intervention. |
| Can variants and evolutionary evidence predict coupling? [Sectors](https://pubmed.ncbi.nlm.nih.gov/19703402/) and [mutational maps](https://www.nature.com/articles/s41586-023-06954-0) | Variant, epistasis, rescue and probe-capacity contrasts use measured effects. The current mutation map links observations to substitutions. | Validate unseen substitutions separately from stability and expression. Compare with evolutionary and spatial baselines on disjoint families. |
| Does modulation affect binding, assay response or assembly? [Multisite pharmacology](https://pmc.ncbi.nlm.nih.gov/articles/PMC11060431/) | Functional dose profiles and replicate contrasts, [response scales](response_scales.md), oligomer redistribution and mixture checks preserve the endpoint. | Predict a withheld probe, dose or mixture. Test direct activity, context and assembly alternatives separately. |
| Can a fast predictor generalize to design? [PASSer](https://pubmed.ncbi.nlm.nih.gov/37102691/) | Recovery panels, site and pose handoffs, exposure selection and measurement planning use provider outputs and stated objectives. | Benchmark a learned score against geometry with family and training-overlap controls. Require separate evidence for binding, functional action and transfer. |

**Objective coverage.** N01, N02, N04, N08 and P01–P03 span the first
six rows. N12, N13, P04, P08 and P09 motivate assembly, variant and
dynamic tests. N03 needs evidence retrieval and provenance. N05 and
P06 call for [budgeted measurements and simulations](simulation_budget.md).
N06, N09, N10, P05 and P10 still need independent predictive validation
for learning and design, including bifunctional and generated candidates.
N07, N11 and P07 apply throughout. The [needs](RESEARCHER_NEEDS.md) and
[extensions](PROPOSED_EXTENSIONS.md) remain open to other approaches.

## Five controls

Start with exact values in reduced units, except for rates. Concentrate on
what each observation can distinguish. Each row changes one feature of
a reference. Other features remain fixed by construction. These are
diagnostic contrasts, potentially overlapping in molecular data.

| Control | Reference and change | Signal to recover | Tempting but insufficient readout |
| --- | --- | --- | --- |
| M · Mechanical | Independent harmonic coordinates versus a coupled pair under the same unit load | Remote displacement from zero to 1/3 | An unloaded mean or state fraction |
| P · Population | States A and B with weights 3:1, then selectively favor B by a factor of nine | B rises from 1/4 to 3/4 | A static contact map |
| F · Fluctuation | Equal mass at −1 and +1 moves to −2 and +2 | Variance from 1 to 4 | Mean remains zero |
| K · Kinetic | A→B and B→A rates (1, 3) become (4, 12) per second | Relaxation rate from 4 to 16 per second | B remains at 1/4 |
| N · Null | Repeat all reference conditions, including state-independent ligand preferences | No change on any monitored axis | A nonzero background fluctuation |

For M use unit diagonal stiffness in the reference and add one unit
spring between the coordinates. The coupled equations are 2x − y = 1
and 2y − x = 0. For P fix the probe's state preference separately.
A uniform preference gives a **population shift with zero binding
cooperativity**. For K, detailed balance in this two-state model gives
the stationary fraction directly from the ratio. These simple results
supply independent targets for arithmetic checks.

Record the applicable observable, prediction inputs, withheld quantity,
control and failure condition for each method. Missing evidence and
an inapplicable method are different from an observed zero. Do not pool
these rows into a universal success rate. Introduce sampling noise and
mixtures only after the exact contrasts. Synthetic recovery is a check of
definitions and computation. It gives no estimate of accuracy on proteins.

## First forecast and independent test

For two distinct binding sites assume conditional independence within
each state. Let p be normalized ligand-free state probabilities, m and r
the positive **relative association** factors for modulator and probe.
Conditioning on modulator occupancy gives qᵢ = pᵢ mᵢ / Σⱼ pⱼ mⱼ.
The association ratio α = Σᵢ qᵢ rᵢ / Σᵢ pᵢ rᵢ is reciprocal under
exchange of the ligands. This proposed model isolates linkage through
redistribution. It cannot capture direct within-state interactions.
The formulas follow by summing the state weights for empty, singly
occupied and doubly occupied sites.

With m = (1, 9), the P control gives α = 5/3 for r = (1, 3),
3/5 for r = (3, 1), and 1 for r = (1, 1). Reversing a preference
changes the sign of log α despite the same population shift. The factors
are independent inputs. A functional activation label, a dose profile
and a state transition rate each require additional evidence.

**Validation sequence.** First test reciprocity, permutation, scale,
indistinguishable state splitting, poor support and the null. Then check
the [LandscapeMT handoff](#providers-and-a-first-landscapemt-check).
For a molecular test, freeze states across conditions and estimate p, m
and r independently of treated fractions and the reciprocal binding
measurements. Compare against unchanged populations and α = 1 using
total variation and absolute log-ratio error. Require independent replicates,
state coverage, uncertainty on paired improvements and a useful margin
chosen before observing the answers. Report a missing input or an
unidentifiable preference as unresolved. Reserve a separate family
before claiming transfer. No current pair has been qualified here.

## Providers and a first LandscapeMT check

These are published source snapshots inspected for this audit. See the
[previous executed pilots](ECOSYSTEM.md#aurora-a-and-tpx2) for distinct
runtime evidence. Each link fixes the source revision.

| Provider | Public surface and proposed use |
| --- | --- |
| [LandscapeMT](https://git.uibcdf.org/MolI/landscapemt/src/commit/3807806f00b53fb2769acdbf1f404b8888c08d15/landscapemt/equilibrium/profiles.py) | `basin_populations`, `free_energy_profile` and `extract_backbone_dihedrals` cover explicit basins, distributions and molecular descriptors. [Benchlab](https://git.uibcdf.org/MolI/landscapemt/src/commit/3807806f00b53fb2769acdbf1f404b8888c08d15/landscapemt/benchlab/__init__.py) includes double wells, Gaussian mixtures and Langevin integration. |
| [MolSysMT](https://git.uibcdf.org/MolI/molsysmt/src/commit/145e7d3e897d9f5e010e5c10b468cbcda6c8a39a/molsysmt/__init__.py) | `systems`, `select` and `get` supply saved inputs, identities and frame observations. |
| [ElastNetMT](https://git.uibcdf.org/MolI/elastnetmt/src/commit/ef376ef07f1d6bdc6edf22191d323d86a8744622/elastnetmt/__init__.py) | `directional_response` and `covariance_force_response` support controlled mechanical comparisons. |
| [TopoMT](https://git.uibcdf.org/MolI/topomt/src/commit/24852ac7f9aa6c7088b8f6779c7c4f64d77471c4/topomt/__init__.py) | `get_topography` and `get_provider_output` supply pocket observations, subject to correspondence across frames. |
| [BindingMT](https://git.uibcdf.org/MolI/bindingmt/src/commit/27aa8d0e19ddab075490b8edfb9b95203c2d62b7/bindingmt/__init__.py) | `characterize_interface` and `dock` support interaction checks. Experimental `free_energy.estimate_mm_gbsa` needs its own validation before using energies for preferences. |
| [PharmacophoreMT](https://git.uibcdf.org/MolI/pharmacophoremt/src/commit/992fc65fbc768c1c61092d5fd78fdec305d19468/pharmacophoremt/__init__.py) | `model` and `compare_pharmacophores` support comparisons of mapped hypotheses across states. |
| [MolSysViewer](https://git.uibcdf.org/MolI/molsysviewer/src/commit/76c92fbb304b1050635b308f8c2b1856a2428828/molsysviewer/__init__.py) | `new_view` can help inspect selections and frame alignment. |
| [Sabueso](https://git.uibcdf.org/MolI/sabueso/src/commit/c75be3c192bcb3e2682813fc16fe95f311549909/sabueso/__init__.py) | `KnowledgeQuery` and `compose_packet` can organize reported evidence, with provenance and independent review of assay comparability. |

LandscapeMT has an implementable first boundary even while its
[kinetics and reweighting plans](https://git.uibcdf.org/MolI/landscapemt/src/commit/3807806f00b53fb2769acdbf1f404b8888c08d15/devguide/SCIENTIFIC_PLAN.md)
are still ahead. Its package was absent from the shared environment.
An import from the clean checkout reached Benchlab and failed on the
unbuilt `landscapemt._rust` extension. The provider declares a native
build. No compiled provider or successful live integration is claimed.

**First joint check under [LandscapeMT #1](https://git.uibcdf.org/MolI/landscapemt/issues/1).**
With a built provider, send four reduced coordinates (−1, −1, −1, +1)
to `equilibrium.basin_populations` with kT = 1 and the split at zero.
Preserve source IDs and assignments. Require (3/4, 1/4) and zero
unassigned mass. As a separate calculation use explicit weights
(1, 1, 1, 9) to check the forecast (1/4, 3/4). Moving a frame outside
the basins must expose its missing mass. Reject an incomplete ensemble
before prediction. Then use a known double well to assess sensitivity
to block size and initial basin, including a trapped sample. Retain joint
resamples or their covariance for uncertainty propagation, since fractions
must sum to one. This is a proposed provider check. The related
[tracked pocket study](https://git.uibcdf.org/MolI/landscapemt/issues/3)
also needs structural identity and sampling provenance. No generic
estimator or simulation engine belongs in AlloMT.
