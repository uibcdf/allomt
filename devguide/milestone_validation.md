# Evidence from five development milestones

**31 December 2026.** The work used published measurements, existing
validation receipts and bounded CPU calculations. The five records
identify the completed comparisons and the remaining provider and data
conditions.

## PKLR intermediate interventions

[AlloMT #87](https://git.uibcdf.org/MolI/allomt/issues/87) ·
[Frozen protocol](https://git.uibcdf.org/MolI/allomt/issues/87#issuecomment-23067) ·
[Driver](../examples/evaluate_pklr_interventions.py)

Compare the absolute change in FBP–PEP coupling of alanine mutants
against the model's loss of its leading route after masking an
intermediate position in every mapped tetramer subunit. Use the whole
protein scan (PMID 28407397) and its own wild-type row from
PYK-SubstitutionOME v4. The primary template is the 4IMA C436M
tetramer. The 4IP7 S12D tetramer is a distinct background sensitivity.
Both use citrate at the substrate site. Read alanine measurements only
in a separate study with a mapped alanine binding site.
[Tang and Fenton](https://doi.org/10.1002/humu.23231) ·
[PYK-SubstitutionOME](https://doi.org/10.1093/database/baad030) ·
[Prior mechanical reanalysis](https://doi.org/10.1016/j.bpj.2019.03.026)

Both models use the deposited A–D geometry, one Cα per author
position, an 8 Å contact cutoff and the first 32 positive GNM modes
from ElastNetMT. Altloc A is preferred, with the first available label
used when A is absent. An all-mode call exceeded the local time budget.
A 4IMA calibration through the provider reached the 32-mode
correlations in 3.97 s. The protocol change was recorded before
generating the model rankings. [Resource record](https://git.uibcdf.org/MolI/allomt/issues/87#issuecomment-23086)

Choose the chain A Cα closest to any heavy atom of FBP A and of
citrate A as the endpoints. Exclude author positions touching either
ligand within 4.5 Å in any subunit and the template's engineered
position. Require an identical amino acid at the position in all four
subunits and in the assay. Rank by increase in weighted shortest-path
cost after masking the position, summed current along weighted and
unit-weight contact networks, mean degree across subunits, and
proximity to both ends. Proximity uses the smallest sum of the two
distances across available copies. Ties use author number.
The network mask represents a hypothetical intervention in a graph.
An experimental alanine substitution may have different physical effects.

Use the same eligible assay positions for every method. The endpoint
is the mean absolute log fold change in Qax relative to the study's
wild type among the top 20 positions. Require at least a 10% relative
gain over every control. The workbook has 427 single-substitution rows
in the analysis section. Of these, 363 have a usable FBP Qax and basal
affinity, 49 carry the workbook's inactive or unmeasurable basal marker,
and 15 lack a usable coupling estimate. The wild-type Qax is 14.2,
and the basal apparent affinity is 0.22 mM. The comparator excludes
unresolved observations without imputing neutrality.

| Template | Common eligible positions | Mask | Weighted current | Unit current | Degree | Proximity |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4IMA | 287 | 0.7254 | 0.8381 | 0.8381 | 0.7202 | 0.6579 |
| 4IP7 | 318 | 0.6933 | 0.7979 | 0.7911 | 0.7106 | 0.6431 |

Masking lost to the two current scores in both models. Weighted and
unit current selected the same 20 positions in 4IMA, in a different
order. Only seven eligible positions changed the leading path cost in
4IMA, and six in 4IP7. The mask ranking has a tie at the nomination
cutoff in both templates. The primary result favors a contact-only
current baseline for this benchmark and this tested masking rule.

## LandscapeMT population handoff

[AlloMT #88](https://git.uibcdf.org/MolI/allomt/issues/88) ·
[Provider #7](https://git.uibcdf.org/MolI/landscapemt/issues/7) ·
[Driver](../examples/check_landscape_linkage_handoff.py)

The control declares three basins and supplies eight samples with
original indices 11, 13, …, 25. Complete coverage (3, 3, 2) yields
a ratio of 1.94115. Coverage (4, 4, 0) yields 0.64 conditional on the
observed support, with no unassigned samples. The separately declared
analytical range from zero to 0.25 occupancy for C leaves direction
unresolved. In the third case every basin is visited but one frame
is unassigned. Leave the full forecast unavailable in that case.
The consumer contract is covered by exact input tests.

The public `landscapemt.equilibrium.basin_populations` import on
`3807806f` still stops in BenchLab while importing `_rust`. The
owning repository has no published Forgejo release asset or
completed workflow artifact at the receiving checkpoint. The
live handoff remains pending a native artifact or an authorized
site build turn. The code calls the provider through its public API.

For a molecular check, the existing Aurora A replay provides ADP
and TPX2 conditional binding in both directions. It reproduced
coupling estimates of −2.812 and −3.912 kJ/mol and unresolved closure.
The matched, independently measured state-specific association
factors needed to forecast that cycle were unavailable in the reviewed
record. Ruff et al. measured some IR states at 5 °C and used broader
Gaussian distance distributions for the TR-FRET comparison, so those
records cannot populate a matched discrete-state binding forecast at
the steady-state titration conditions. The cycle is suitable as an
evaluation target once matching calibration inputs exist.
[Cycle replay](thermodynamic_coupling.md) ·
[Ruff et al.](https://doi.org/10.7554/eLife.32766)

## Population and exchange in Hsp90

[AlloMT #89](https://git.uibcdf.org/MolI/allomt/issues/89) ·
[Driver](../examples/compare_hsp90_videos.py) ·
[Schmid and Hugel](https://doi.org/10.7554/eLife.57180)

Compare ATP with ATP plus Aha1 in the matched low-salt data. Threshold
the deposited donor-excitation proximity ratio at 0.30 and 0.60, keeping
ambiguous observations unresolved. This is an observed proxy for
low and high FRET. It uses valid intensity denominators and positive
direct acceptor signal. The archive contains 231 reference and 366
treated traces, with seven video IDs per arm. Use odd video IDs to fit
both directions from adjacent pairs with two resolved endpoints. Use
even treated videos to test predictions with recorded separations of
one and four frames. Both starting states occur in all four evaluation
videos at each lag. Unresolved intermediate frames are retained in time
and excluded only when they are endpoints of a scored pair.

Convert the fitted two-state transition probabilities to an effective
stationary fraction and relaxation rate with a 0.2 s frame period.
Apply the existing AlloMT finite-time exchange model. Compare no
change, population only, exchange only and both, using the mean Brier
score across the four videos. Each score measures calibration of the
probability of a high endpoint given the observed starting state.
Lower scores are better. The training model's high-state fraction
moves from 0.214 to 0.396, and its effective relaxation rate changes
from 0.4270 to 0.4309 per second.
[Brier (1950)](https://journals.ametsoc.org/view/journals/mwre/78/1/1520-0493_1950_078_0001_vofeit_2_0_co_2.xml)

| Recorded lag | Unchanged | Population | Exchange | Both |
| --- | ---: | ---: | ---: | ---: |
| 1 frame | 0.041911 | 0.041723 | 0.041911 | 0.041720 |
| 4 frames | 0.064689 | 0.062893 | 0.064888 | 0.063060 |

Population change gives a small benefit in three out of four videos
at both lags. Exchange alone gives a difference under 2 × 10⁻⁷ in
the mean score at one frame and degrades it at four. The reduced
model concerns the observed endpoint over these lags and this
preparation. The paper resolves four hidden states and a different
set of kinetic parameters. Measurement noise, hidden states and the
selection of observable molecules limit microscopic interpretation.
The four-video split tests generalization within the acquired
experiment. A separate functional ATPase prediction is future work.

## Sabueso acquisition and curated evidence

[AlloMT #90](https://git.uibcdf.org/MolI/allomt/issues/90) ·
[Driver](../examples/replay_sabueso_allostery_evidence.py)

Sabueso's Europe PMC `get_article` received one exact DOI match each
for the Schmid–Hugel Hsp90 and Tang–Fenton PKLR papers. A predeclared
PMID lookup returned zero matches. Acquisition was recorded with
Sabueso 0.17.0+159.gcc0a1b7f. A subsequent offline replay recovered the
same publication records and curated observations with zero network
attempts. The replay carries its own execution IDs and timings.

The example supplies curated observations with original source locators.
Sabueso supplies their publication identity and provenance. AlloMT
joins records by target, construct, site, modulator, assay, condition,
endpoint and unit. The measures are Hsp90's closed population in the
Aha1 arm and PKLR wild-type Qax for FBP. Bounds indicate published
summary values plus or minus the reported errors for these examples.
A controlled pair of opposite signs on one synthetic context stays
visible as two assertions. The unmatched publication request has its
own acquisition status. A connector failure also keeps its own status
and prevents joining a claim to an unverified publication.
[Sabueso](https://github.com/uibcdf/sabueso) ·
[Europe PMC](https://doi.org/10.1093/nar/gkad1085)

## Transfer across families

[AlloMT #91](https://git.uibcdf.org/MolI/allomt/issues/91) ·
[Driver](../examples/compare_family_holdouts.py)

Join the fixed [whole-family](validation/heldout_design_panel.json)
and [residue holdout](validation/residue_holdout_panel.json) manifests
to their earlier execution receipts. Require all three methods to have
a rank for the paired comparison. Geometry recovers 2/6 families in
the top three. Functional PRS and mechanical contrast recover 1/6
each. Marginal reciprocal ranks are 0.4180, 0.1490 and 0.1272,
respectively. Adding the related-family SHP2 case gives 2/7, 1/7 and
1/7. The paired rows and the original methods' status are preserved.

A leave-one-family-out rule picks one mechanical method by its top-three
performance on the other families, with a tie resolved in favor of
functional PRS. It recovers 0/6 on the withheld families. This
retrospective result supports keeping the geometry baseline in an
independent follow-up. The two mechanical wins occur in different
families. Structural localization accuracy here describes the detected
pocket candidate set. A prospective mutation, affinity or design
comparison requires an independently measured endpoint on a new cohort.

## Shared inputs and reproduction

Keep these verified originals in the [shared data root](shared_development_data.md).
AlloMT owns the copies. Review their use when commissioning a further
intervention, a new Hsp90 split or a different bibliographic capture.

| Relative path | SHA-256 | Original source |
| --- | --- | --- |
| `structures/4IMA.pdb` | `0efcab89c61b7ec56da2f850c7fa51db80289e090ff4ef3e3d9cf577028d12c7` | [4IMA](https://files.rcsb.org/download/4IMA.pdb) |
| `structures/4IP7.pdb` | `7b9937d27f851094586a07635e2f4de48d3d36a98c4bc27f1232c3cb015e3a1b` | [4IP7](https://files.rcsb.org/download/4IP7.pdb) |
| `references/pyk_substitutionome/PYK-SubstitutionOME-v4.xlsx` | `eecff4b10ea39aeed45bb331c476980093eae7043a638688878521bc063cc329` | [Version 4 workbook](https://github.com/djparente/PYK-DB/blob/main/PYKSubstitutionOME_Version_4_Released_Mar_29_2023.xlsx) |
| `references/hsp90_aha1/elife-57180-fig2-data1-v1.zip` | `59d567d0cb496d802b2e18a6cfe344d0a04d67faf984272a1e595b26a631e3f4` | [Figure 2 source data 1](https://cdn.elifesciences.org/articles/57180/elife-57180-fig2-data1-v1.zip) |
| `references/sabueso_allostery/europepmc.sqlite` | `9b267bbe3505a47e430681333cb6f5fef1a3826f3f3d39895899d156dfe7179e` | [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search), via Sabueso |

```bash
export ALLOMT_MILESTONE_DATA=/fast_data_2/MolI/allomt/local_data
export PYTHONPATH=src
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
book="$ALLOMT_MILESTONE_DATA/references/pyk_substitutionome/PYK-SubstitutionOME-v4.xlsx"
python -B examples/evaluate_pklr_interventions.py "$ALLOMT_MILESTONE_DATA/structures/4IMA.pdb" "$book"
python -B examples/evaluate_pklr_interventions.py "$ALLOMT_MILESTONE_DATA/structures/4IP7.pdb" "$book"
python -B examples/compare_hsp90_videos.py "$ALLOMT_MILESTONE_DATA/references/hsp90_aha1/elife-57180-fig2-data1-v1.zip"
python -B examples/replay_sabueso_allostery_evidence.py "$ALLOMT_MILESTONE_DATA/references/sabueso_allostery/europepmc.sqlite"
python -B examples/compare_family_holdouts.py
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_milestone_cases.py
```

Append `--bibtex` to the PKLR, Hsp90 or Sabueso commands to use
the existing Ackredit session boundaries. The family replay reads
previously computed ranks with their original receipts. It runs no
structure detection or mechanical scoring. The LandscapeMT example
requires a provider with its native extension available.
