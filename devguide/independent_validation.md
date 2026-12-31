# Independent allostery validation cases

**31 December 2026.** [AlloMT #92](https://git.uibcdf.org/MolI/allomt/issues/92)
records the frozen comparisons and the conditions needed to finish the open
cases. Replay published inputs and existing trajectories before requesting
new sampling. A completed comparison can refute its proposed predictor.

## 1. Target-level literature evidence

Query Sabueso by UniProt accession through the Europe PMC mention API. A
bounded mention list has its source hit count and acquisition status. Verify
curated source articles by exact DOI before attaching each observation to a
target, isoform, site, assay, condition and endpoint. An accession mention
alone makes no biochemical assertion. Review independently whether the
underlying measurements use matching conditions.

| UniProt | Reported accession mentions | Received | Reviewed observation |
| --- | ---: | ---: | --- |
| P30613 | 43 | 12 | FBP coupling in wild-type human liver pyruvate kinase |
| P14618 | 438 | 12 | Phenylalanine decreases turnover of human PKM2 at fixed FBP |
| P35557 | 37 | 12 | Curated observation unavailable in this example |

The bounded responses did not include the two curated papers. Exact DOI
lookups verified both. The curated phenylalanine contrast is −134.4 s⁻¹
with a descriptive enclosure of [−166.4, −102.4] s⁻¹. The offline replay had
zero network attempts. Shared assay disagreements use the same context
rule as the [synthetic conflict guard](milestone_validation.md#sabueso-acquisition-and-curated-evidence).
[Human PKLR assay](https://doi.org/10.1002/humu.23231) ·
[PKM2 Table 3](https://doi.org/10.7554/eLife.45068.011) ·
[Target driver](../examples/find_target_allostery_evidence.py)

## 2. LandscapeMT sampling and receiving

LandscapeMT remained at `3807806f`. The shared development prefix had no
installed package, the source import still needs the BenchLab native
extension and Forgejo had no published asset at the check. Keep the three
consumer controls for full basin coverage, an unvisited basin and an
unassigned observation. Once the provider is executable, compare returned
assignments and support first, then compare whole-start and block-based
occupancy uncertainty against the declared equilibrium of the known-state
example. The scientific test requires the real provider. The site build
turn or a qualified native artifact is pending.
[AlloMT #88](pending_proposals/landscape_linkage_receiving.md) ·
[LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7) ·
[Known-state controls](linkage_sampling.md)

## 3. Independent molecular linkage

Keep Aurora A ADP–TPX2 conditional binding as a reserve endpoint. Its
replayed conditional couplings differ and reciprocal closure is unresolved.
The reviewed spectroscopy and affinity assays do not provide a consistent
discrete-state calibration at the same conditions.

Consider BsPFK PEP–F6P as a second candidate. The primary thermodynamic
study provides reciprocal binding context and apparent ligand-binding
quantities. The apo and bound structures and methyl NMR provide independent
structural and spectroscopic observations. They do not supply the joint
apo basin weights and two sets of state-specific association factors that
the prospective forecast needs. Preserve the conditional observations for
evaluation and obtain matched microscopic calibration separately.
[Aurora A cycle](thermodynamic_coupling.md) ·
[BsPFK thermodynamic experiments](https://pmc.ncbi.nlm.nih.gov/articles/PMC18104/) ·
[BsPFK methyl NMR](https://pmc.ncbi.nlm.nih.gov/articles/PMC9924234/)

## 4. Functional transfer on paired dates

Use the LacI F164T source and Q294V target with operator O2, 260 repressors
per cell and 0 or 1000 µM IPTG. Average repeats within each date and
condition. Train the additive IPTG effect on three 2018 dates and reserve
the treated Q294V response on three 2019 dates. The target untreated
measurement supplies the baseline forecast. A change above 0.10 fold-change
units counts as useful on this scale. The dates and gain criterion were
[frozen before scoring](https://git.uibcdf.org/MolI/allomt/issues/92#issuecomment-23148).

The transfer recovered the increase on all three reserved dates. Average
absolute error fell by 0.3049. The empirical central range over 27 paired
date resamples was [0.0462, 0.4880], crossing the prespecified 0.10 gain.
Three dates provide a limited assessment of sampling uncertainty. An exact
enumeration here refers to the finite resampling distribution.
[Primary study](https://doi.org/10.1073/pnas.1907869116) ·
[Archived project](https://doi.org/10.5281/zenodo.2721798) ·
[Transfer driver](../examples/compare_laci_paired_transfer.py)

## 5. Population and exchange in a different Hsp90 preparation

Use the separately prepared wild-type and A577I homodimer ATP arms
(`pointMut/atp` and `pointMut/atp577I`). They are distinct from the earlier
Aha1 arms and come from the same publication. Fit odd movies, evaluate
even treated movies and keep the original corrected-channel thresholds
and 0.2 s time step. The estimates from training change from 0.1293 to
0.3427 for the high-proximity population and from 0.8076 to 0.5679 s⁻¹ for
the sum of exchange rates. The outcome is a prediction about the observed
two-state proxy in these preparations.

| Horizon | Unchanged | Population | Exchange | Both |
| --- | ---: | ---: | ---: | ---: |
| One frame | 0.044369 | 0.041987 | 0.042033 | 0.040830 |
| Four frames | 0.123283 | 0.098590 | 0.095341 | 0.080952 |

Entries are mean Brier loss on the three withheld treated movies. The
two-change model gives the lowest loss at both horizons.
[Schmid and Hugel](https://doi.org/10.7554/eLife.57180) ·
[Frozen split](https://git.uibcdf.org/MolI/allomt/issues/92#issuecomment-23145) ·
[Mutation label correction](https://git.uibcdf.org/MolI/allomt/issues/92#issuecomment-23158) ·
[Kinetic driver](../examples/compare_hsp90_videos.py)

## 6. CARDS eligibility in saved PDZ2 trajectories

Compare Lys38 and Lys72 at 0.5 ns and 1 ns frame intervals in all four
archived Schneider systems, keeping the ten independent runs in each
system separate. For χ1, both apo starting families have constant
disorder labels on common frames, and the peptide groups have variation
for at most one reporter in the pooled result. All eight pooled DD scores
are zero with inadequate joint regime support.

Screened χ2, χ3 and χ4 on odd runs only. None supplied at least 25 common
frames per disorder label and reporter in each condition and start
family. The even-run contrast stays unscored. This limits the matched
regime comparison on this reporter panel and these saved cadences.
[Independent reporter selection](https://doi.org/10.1038/s41467-022-33687-x) ·
[Trajectory archive](https://doi.org/10.5061/dryad.3r2280gf2) ·
[Screening rule](https://git.uibcdf.org/MolI/allomt/issues/92#issuecomment-23156) ·
[CARDS driver](../examples/compare_pdz2_cards.py)

## 7. PDZ2 paths against an independent structural reporter

Map the peptide C-terminal valine from 3LNY to Leu18 Cα and take Glu47
from the middle of the 3LNX class-1 helix. Freeze five paths in the
unliganded receptor before reading the NMR assignments. Use 8 Å Cα
contacts and 32 positive GNM modes. Exclude the endpoints and positions
within 5 Å of peptide heavy atoms. Score only matched amides with
observations in both BMRB records. The observable is the Euclidean
change in the proton and one-fifth-scaled nitrogen shifts.

Of 75 structurally eligible positions, 69 had both amide assignments.
Mean shift in ppm for the leading ten was 0.1170 for weighted and
uniform current, 0.0872 for path membership, 0.0438 for masking, 0.2982
for degree and 0.1118 for endpoint proximity. Path, mask and degree
had cutoff ties resolved by author number. Weighted current did not
gain the prespecified 10% over uniform current. Chemical shift changes
measure the amide environment. A functional intervention is still needed
for a transmission claim.
[Frozen structure-only receipt](https://git.uibcdf.org/MolI/allomt/issues/92#issuecomment-23161) ·
[Apo NMR](https://doi.org/10.13018/BMR34688) ·
[Peptide-bound NMR](https://doi.org/10.13018/BMR34689) ·
[Route driver](../examples/compare_pdz2_route_reporters.py)

## 8. GCK covariation with abundance controls

Project one UniProt GCK row per species onto P35557 using a global
alignment and BLOSUM62. Use separate mammal and ray-finned fish panels.
Retain the 1V4S glucose-contact receiver and reserve positions divisible
by five outside the 5 Å glucose shell. Compare maximum corrected mutual
information, conservation and Cα proximity. Score mean activity loss within
a position using paired measured substitutions with abundance at least
0.75. This restricts the cohort and does not exclude all post-translational
or stability effects.

The mammal panel had 64 rows and the fish panel had 41. Both had an
effective weight of 1 under the 80% identity rule. Mammals gave 19 scored
positions and 212 eligible substitutions. Rank correlations with loss
were 0.302, 0.021 and 0.102 for covariation, conservation and proximity.
The fish receiver had no usable corrected pair, leaving zero inter-panel
comparison positions. These figures describe one sparse comparison
without independent evolutionary replication.
[Activity measurements](https://doi.org/10.1186/s13059-023-02935-8) ·
[Abundance measurements](https://doi.org/10.1186/s13059-024-03238-2) ·
[Prespecified assay filter](https://git.uibcdf.org/MolI/allomt/issues/92#issuecomment-23155) ·
[Covariation driver](../examples/compare_gck_covariation.py)

## 9. Assembly-specific activity

PKM2 still lacks matched activity and calibrated assembly weights for
the same FBP and phenylalanine exposure. The new QR2 candidate resolves
monomer, dimer and ligand-bound dimer species, and compares their
chemistries with catalytic measurements. The Figure 4 nMS experiment
used 10 µM QR2, while the catalytic experiment used 10 nM enzyme in
the BNAH/menadione assay. The reported mass photometry Kd values are
useful evidence of ligand-dependent association. They do not provide
independent state activities or calibrated fractions for the exact
staged catalytic assay. A quantitative held-out activity prediction
remains open.
[PKM2 replay](assembly_function.md) ·
[QR2 methods and Figure 4](https://doi.org/10.1021/acs.biochem.6c00461)

## 10. New structural families

Use one [pinned panel](validation/second_family_holdout.json) with the
same TopoMT pockets and 10 Å/10-mode ElastNetMT mechanical scores for
each fully evaluated receptor. Rank by geometry, functional PRS
and contrast with matched receiver controls. Top three and 50% minimum
mapping coverage were fixed in advance. Results preserve the distinction
between low rank, missing detection and an unavailable calculation.

| Case | Candidates | Best Jaccard | Geometry rank | PRS rank | Control contrast rank |
| --- | ---: | ---: | ---: | ---: | ---: |
| AR BF-3 | 18 | 0.300 | 8 | 10 | 1 |
| HIF-2α/ARNT PAS-B | 15 | 0.810 | 1 | 1 | 11 |
| BsPFK PEP-analogue site | 82 | 0.476 | 80 | Unavailable | Unavailable |

Both fully evaluated cases mapped all reference residues. There was no
score tie spanning the top-three cutoff in the reported rankings. The AR test uses
the TRIAC copy at BF-3, distinct from the AF-2 copy in 2PIU, and the
coactivator interface of 1T63 as the receiver. The HIF-2α case maps the
buried cavity from 4GHI onto 3F1P and uses its α-side dimer interface.
These are structural recoveries. The PFK tetramer hit the wall cap on
two full solver paths. The sampling traceback reached native pocket
descriptors and subsequently the sparse mode solver. Keep it as an
incomplete paired comparison. The separate detector-only replay
found the reference pocket at rank 80 of 82. Geometry records a rank
miss and the mechanical scores are unavailable.
[AR experiments](https://doi.org/10.1073/pnas.0708036104) ·
[HIF-2α experiments](https://pmc.ncbi.nlm.nih.gov/articles/PMC3604136/) ·
[PFK reserve](https://www.rcsb.org/structure/3U39) ·
[Panel driver](../examples/evaluate_design_panel.py)

## Inputs and replay

Keep the following verified originals under
`references/independent_allostery/` in the [shared data root](shared_development_data.md).
The panel manifest and drivers pin the deposited structure checksums.
AlloMT maintains these copies while #92 uses them. Recheck their use and
integrity when refreshing a source or closing its remaining comparison.

| File | Source | SHA-256 |
| --- | --- | --- |
| `target-mentions.sqlite` | Sabueso Europe PMC recording | `475563ded11aa957af5cee907f144f4444101ba4825caaa4d1be7c5eac1f6dc3` |
| `laci-compiled.csv` | [Chure et al. compiled table](https://github.com/RPGroup-PBoC/mwc_mutants/blob/0f89b3920c6f7a8956f48874615fd1977891e33c/data/csv/compiled_data.csv) | `69bb8960329ae7a40e36f61f7df931a68c417214a9519b18ba10682ae5d96aa9` |
| `bmr34688_3.str` | [BMRB 34688](https://doi.org/10.13018/BMR34688) | `447cf5af24341c99724393c78e887c52bdfe72b0d0356b4cc6ce08841c5e5e76` |
| `bmr34689_3.str` | [BMRB 34689](https://doi.org/10.13018/BMR34689) | `6d1390dbde33bd33b699238fe0f32646966dfaec5f581d47c225f602638eb0d5` |
| `gck-activity.csv` | [Gersing activity table](https://github.com/KULL-Centre/_2024_Gersing_GCKabundance/blob/e77eeb3a3a3ec89baf4ac0e4196a041f7d5d32ae/data/activity.csv) | `f7efb1d51dd380fcd275c56da70592634b945579bbdf3acc065ffe226c19e7cd` |
| `gck-abundance.csv` | [Gersing abundance table](https://github.com/KULL-Centre/_2024_Gersing_GCKabundance/blob/e77eeb3a3a3ec89baf4ac0e4196a041f7d5d32ae/data/abundance.csv) | `75fdeece9cc1c1a35a417956b1e9d5c62c39fe0a4a7c91a364bc43111c837dc7` |
| `gck-40674.tsv` | [UniProt](https://www.uniprot.org/) GCK Mammalia (40674) | `66cc8b5984f534ffe2ffa4f36f1fc96dde52717b0f2c3e60d6dc6e942cf75087` |
| `gck-7898.tsv` | [UniProt](https://www.uniprot.org/) GCK Actinopterygii (7898) | `9472ec6131b702978f3fe1a21eedb0e38115cf8fbbedfbc9d822d44a0892f391` |

The UniProt queries used `gene_exact:GCK`, `taxonomy_id` for each
clade and length 430–490. The captured result counts were 184 and 137.
The cases use the public tables for research with the original source
notices in the same directory.

```bash
root=/fast_data_2/MolI/allomt/local_data
input="$root/references/independent_allostery"
pdz="$root/trajectories/pdz2-dryad-3r2280gf2/md-trajectories.zip"
hsp="$root/references/hsp90_aha1/elife-57180-fig2-data1-v1.zip"
work=$(mktemp -d)
export PYTHONPATH=src:examples
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1

python -B examples/find_target_allostery_evidence.py "$input/target-mentions.sqlite" \
    --target P30613 --target P14618 --target P35557
python -B examples/compare_laci_paired_transfer.py "$input/laci-compiled.csv"
python -B examples/compare_hsp90_videos.py "$hsp" --study a577i
python -B examples/compare_pdz2_cards.py "$pdz" "$root/structures/7QCX.pdb"
python -B examples/compare_pdz2_cards.py "$pdz" "$root/structures/7QCX.pdb" --screen-distal
python -B examples/compare_pdz2_route_reporters.py "$root/structures" --measurements "$input"
python -B examples/compare_gck_covariation.py "$input" "$root/structures/1V4S.pdb" --score
for target in androgen_bf3 hif2_pasb; do
    python -B examples/evaluate_design_panel.py --structures "$root/structures" \
        --manifest devguide/validation/second_family_holdout.json --case "$target" \
        --output "$work/$target.json" --summarize
done
```

For the BsPFK geometry-only replay, copy the fixed manifest to the
temporary directory and set `protocol.measure_mechanics` to `false`.
Use the same command with `--case bs_pfk` and that temporary manifest.
The geometry-only receipt uses the identical pocket detector and ranking rule.

Use the site job limits for each case and retire the temporary output
directory after inspection. The CARDS screens read one extracted NetCDF
file at a time. The distal screen took about 35 s and 481716 KiB peak RSS.
Use the Ackredit options from each driver for the method bibliography.
Scientific results and the demonstrated provider profile have separate
evidence. The mechanical runs used the shared development source for
ElastNetMT with local owner changes on base `ef376ef`; no published
release equivalence is asserted.
