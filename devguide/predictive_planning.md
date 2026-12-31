# Predictive evidence and mechanism planning

Follow-up: [R17 sequential inference and validation](sequential_validation.md) adds
observed updates, robustness, direct mutant cycles and new population controls.
The outstanding molecular/provider dependencies below retain their own scope.

**31 December 2026.** [AlloMT #93](https://git.uibcdf.org/MolI/allomt/issues/93)
owns the ten follow-ups commissioned after [#92](independent_validation.md).
This increment adds two public operations and new experimental comparisons.
Completed software, completed comparisons and independent predictive support
have different meanings. The remaining input and provider dependencies stay open.

| Milestone | Executed result | Remaining limit |
| --- | --- | --- |
| 1. Reusable target evidence | `assemble_target_evidence`, explicit JSON curation and Sabueso replay | Source identity does not verify a biochemical assertion; curation remains explicit. |
| 2. Discriminating measurements | `plan_mechanism_measurement`, analytical controls and comparison with the coverage planner | Caller-supplied hypotheses, priors and likelihoods; one next experiment. |
| 3. Functional route interventions | GRB2, 30 positions and 171 substitutions after abundance screening | Weighted and uniform current nominate the same five residues. No causal path proof. |
| 4. Paired functional transfer | LacI Q21A/Q21M/Y20I, 6/8/4 reserved dates, uncertainty on both axes | Q21M alone clears the 0.10 gain criterion; same study and shared WT calibration. |
| 5. CARDS regime coverage | Retain the failed PDZ2 qualification and screen the original CAP application | No new checksum-verified, cadence-qualified trajectory received. |
| 6. Diverse sequence support | SH3 animal/fungal panels, effective masses 36/18; 21 common scored positions | Neither panel beats distance; paralogs and a shared reference prevent a phylogenetic independence claim. |
| 7. LandscapeMT receiving | Rechecked provider main, release inventory and public import | Same missing `_rust` extension; [#88](pending_proposals/landscape_linkage_receiving.md). |
| 8. Independent molecular linkage | Screened HCN4 in addition to Aurora A and BsPFK | State-specific nonadditivity uses the experimental cycle being explained. |
| 9. Assembly-specific activity | Screened PMM2 in addition to PKM2 and QR2 | PMM2 association estimates are fitted from activity; matched independent fractions/activities remain missing. |
| 10. Fast-method utility and cost | Nine case records, eight complete paired families; timed AR/HIF-2α replays | PFK mechanics unavailable; timing is end-to-end and measured only for the two new complete cases. |

## Target evidence

`AllosteryEvidenceContext` identifies target, construct, site, modulator,
assay, both compared conditions, endpoint and unit. `AllosteryObservation`
retains direction, source and location. A missing field remains unknown;
equal missing fields never establish compatibility. Comparisons require
exact complete curator-declared context and the same evidence basis.
Only opposing increased/decreased directions set `opposing_directions`.
This is a sign-level comparison, not a quantitative consistency test.

`EvidenceSourceReceipt` separates an exact source identity from a failed
request, a zero-result request and unresolved identity. Unverified claims
stay visible. Synthetic controls have their own identifiers and never become
verified experimental observations. `no_curated_observations` means that the
workflow has no curated observations, even when an accession search finds papers.

The [Sabueso driver](../examples/find_target_allostery_evidence.py) accepts
`--curation` with schema `allomt.target-curation@1` and a `targets` mapping
from accession to serialized observation records. The default PKLR/PKM2
curations remain available. An offline replay verifies their original DOIs;
GCK remains without curated observations. The driver validates target and
DOI mappings before retrieval. Core assembly needs no retrieval dependency.

## Discriminating the next measurement

The [operation](../src/allomt/mechanism_planning.py) uses
[Lindley's expected information criterion](https://doi.org/10.1214/aoms/1177728069),
in bits, on finite caller-supplied hypotheses and categorical outcomes.
It retains each outcome probability and conditional posterior, including
impossible outcomes with no posterior. Missing acquisition must be an explicit
outcome when it is possible. Distributions must sum to one within 1e-12;
only accepted rounding is normalized. Costs share one declared accounting unit.

Choose the affordable experiment with greatest expected information, breaking
exact ties by cost then ID. Choose none when all affordable experiments are
uninformative. Identical likelihood distributions have exactly zero information,
including with unequal priors. This does not fit mechanisms, infer equilibrium,
optimize a portfolio or multiply likelihoods across repeated experiments.

The [synthetic example](../examples/plan_mechanism_measurement.py) compares a
population change with faster exchange. Its coverage planner prefers the
steady-state panel, which supplies two missing measurements. The information
planner prefers the temporal measurement: 0.4248035 bits after accounting
for a 20% acquisition-failure outcome. These are declared example likelihoods,
not experimentally calibrated predictive probabilities. Ackredit credits
Lindley only for this operation, without data-source or unrelated method credit.

## GRB2 intervention and sequence comparison

[Faure et al.](https://doi.org/10.1038/s41586-022-04586-4) provide separately
measured BindingPCA and AbundancePCA fitness. Use their saved measurements,
not fitted MoCHI energies. The [driver](../examples/compare_grb2_interventions.py)
reads four selected originals from their archive. No MoCHI training executes.

The [protocol freeze](https://git.uibcdf.org/MolI/allomt/issues/93#issuecomment-23272)
preceded inspection of aggregate mutation results. The 2VWF template contains
P54A relative to the 56-residue assay sequence. Retain it explicitly; exclude
54, peptide-contact residues, endpoints and positions 7/46/51 exposed in the
paper overview. The geometric endpoints are 56 and 12. Use 8 Å contacts,
32 GNM modes and five routes, with MolSysMT and ElastNetMT public operations.
The [frozen forecast](validation/predictive_planning/grb2-forecast.json) has
SHA-256 `38b806da168910de5c141f3e2a8da0b278404389a1409507a4bd1abd56ec3e4e`.
A later replay reproduced its bytes exactly.

The initial input check stopped because the authors' repeated WT rows have
small measured offsets from zero. The [recorded amendment](https://git.uibcdf.org/MolI/allomt/issues/93#issuecomment-23288)
centers on the unique WT estimate in each assay. Repeated WT rows are fitting
weights, never independent measurements. Require abundance minus WT minus
`1.96 hypot(SE, WT_SE)` to be at least −0.25 native fitness units, assuming
zero covariance because the input lacks it. Average WT-minus-mutant binding
fitness within a position. This screen does not prove unchanged stability.

| Route score | Spearman with binding loss | Mean loss of first five |
| --- | ---: | ---: |
| Weighted current | 0.106 | 0.0661 |
| Unit current | 0.097 | 0.0661 |
| Path participation | −0.362 | 0.0157 |
| Masking | 0.054 | 0.0462 |
| Degree | 0.021 | 0.1067 |
| Endpoint proximity | 0.076 | 0.0737 |

All methods share 30 eligible positions and 171 substitutions. Top-five ties
use residue number; the report retains the tie indicator. No residue nomination
in this comparison demonstrates transmission along an entire molecular path.

The supplied PF00018 seed and chicken/human mapping give animal and fungal
panels of 37 and 18 rows, including the same human reference. Effective masses
are 36 and 18 under the existing >80% identity weighting rule. They have 42
and 43 complete columns. The two amoebozoan seed rows are not assigned to
either panel. This is the supplied seed, not the paper's larger 8,852-row MSA.
The aligned paralogs can have different binding partners.

| Panel | Covariation correlation | Conservation correlation | Distance correlation |
| --- | ---: | ---: | ---: |
| Animals | 0.006 | −0.035 | 0.458 |
| Fungi | 0.370 | 0.123 | 0.458 |

Both comparisons use the same 21 positions and 102 abundance-screened
substitutions. Score maximum APC-corrected mutual information to the supplied
peptide-contact receiver, negative column entropy and negative distance.
The larger effective mass resolves the previous GCK coverage obstacle, but
does not establish a predictive advantage or independence from shared ancestry.

## LacI dates and uncertainty

The [extended driver](../examples/compare_laci_transfer_blocks.py) calibrates
the WT IPTG response on 25/26/30/31 January 2018, averaging repeated
measurements within a date and dose. Reserve complete Q21A, Q21M and Y20I
dates from 1 February 2018 onward. All use O2, 260 repressors and 0/1000 µM
IPTG. The input's literal `wt` identity is explicitly mapped to WT; the
initial case mismatch failed before any prediction was evaluated.

Resample paired source dates and paired target dates separately in 4,096
draws, seed 9314. Re-estimate the source effect in each draw and preserve
the baseline/transfer pairing on each target date. The mean training effect
is 0.93193 fold-change units. Predictions are additive and are not clipped.

| Reserved preparation | Dates | Mean reduction in absolute error | Empirical central 95% range | Lower bound ≥ 0.10 |
| --- | ---: | ---: | --- | --- |
| Q21A | 6 | 0.2496 | [0.0620, 0.3776] | No |
| Q21M | 8 | 0.4680 | [0.3904, 0.5590] | Yes |
| Y20I | 4 | 0.1141 | [−0.0062, 0.2311] | No |

This expands experiment-date support beyond the earlier three-date case.
It is conditional on the observed dates and uses the same publication,
assay and shared WT calibration; it is not replication by another laboratory.
[Original study](https://doi.org/10.1073/pnas.1907869116) ·
[Archived data](https://doi.org/10.5281/zenodo.2721798)

## Remaining input requirements

**CARDS.** Preserve the [PDZ2 regime failures](independent_validation.md#6-cards-eligibility-in-saved-pdz2-trajectories).
The [original CAP study](https://doi.org/10.1021/acs.jctc.6b01181) examines
WT and S62F and reports microsecond-scale sampling. It is a relevant
candidate, but this increment did not receive its raw trajectories with
verified cadence and run boundaries. A failed full-text API request does
not establish that the data are unavailable. Do not replace the failed
coverage criterion with a pooled score or generate an unallocated simulation.

**LandscapeMT.** Remote main remained `3807806f00b53fb2769acdbf1f404b8888c08d15`,
with an empty release inventory. The real public import again stopped at
the absent BenchLab `_rust` extension. The estimator never executed.
Keep [#88](https://git.uibcdf.org/MolI/allomt/issues/88) and
[provider #7](https://git.uibcdf.org/MolI/landscapemt/issues/7) open until
a qualified artifact or an operator-approved native build permits receiving.

**Molecular linkage.** In the [HCN4 study](https://doi.org/10.1016/j.bpj.2020.07.038),
Eqs. 5–6 derive state-specific nonadditivity using the measured overall
nonadditivity. Reusing those values to predict that same cycle would be
circular. The population-only component is a useful distinct future test,
but this study does not supply independent calibration for the currently
requested two-ligand forecast. Aurora A and BsPFK retain their prior limits.

**Assembly activity.** The [PMM2 study](https://doi.org/10.1002/mgg3.3)
measures concentration-dependent activity and separately characterizes
assembly by SEC/MALS. Its association constants are derived from the activity
curves under the active-dimer model. Those estimates cannot independently
forecast the same curves. PKM2 and QR2 still lack independently calibrated
fractions and state activities at the exact reserved assay conditions.

## Fast site utility and cost

The [summary driver](../examples/compare_fast_site_methods.py) combines the
six previous held-out families with AR, HIF-2α and the retained PFK record.
Geometry has a rank for all nine; mechanics has ranks for eight. On the
eight complete paired families, top-three recovery is 3/8 for geometry
and 2/8 for each mechanical score. The family-held-out method-selection
rule succeeds on none of these eight. This is a retrospective comparison,
without a claim of functional accuracy or a calibrated performance estimate.

Fresh bounded AR and HIF-2α runs reproduce ranks 8/10/1 and 1/1/11 for
geometry/PRS/control contrast, with no ties spanning the top-three cutoff.
Their end-to-end elapsed times are 17.53 and 14.07 seconds, and peak RSS
318,500 and 328,484 KiB. Each used one native thread, a 4 GiB address-space
bound and a 60-second timeout. These single-process measurements include
imports and all methods; they do not measure marginal mechanical cost.
PFK's two prior full timeouts at a 65-second cap remain incomplete. Its
geometry rank is 80/82; missing mechanical ranks never become rank misses.

## Reproduce and retain

Use the existing shared development environment. New original inputs live
under `references/predictive_allostery/` in the [shared data root](shared_development_data.md).
AlloMT owns their retention while #93 uses them; review on source refresh,
#93 closure or replacement of a comparison. Files retain `moli-users` access.

| Original | SHA-256 |
| --- | --- |
| `2vwf.pdb` | `1c7a5060f91b00bdfd20fb79c395fcdf55a4b8b9bb507c331ab8575d19a7a508` |
| `PF00018_seed.txt` | `1009a01f6d66f74e25aebf4fadd28e185fc0c366c560c9cc4f050fafaafcded1` |
| `PF00018_seed_chicken_human_align.fasta` | `03931d8dcb0662b8fb977c4d6205240149c00b8de8eecce5b1c1d50e41e042a6` |
| `model_data.txt` | `c48ecb5880b3bd62d520939f76d3cac061a17a5fb00fd4bd9dba6d530caf747c` |

The [authors' pinned README](https://github.com/lehner-lab/doubledeepms/blob/2ff329ac54505d953495645dd873faf8fc087a33/README.md)
links `Data.zip`. Retrieve only the four entries: `Data/pdb/2vwf.pdb`,
the two seed files in `Data/3did/GRB2-SH3/`, and
`Data/mochi/GRB2-SH3/mochi__fit_tmodel_3state_sparse_dimsum128/model_data.txt`.
The saved per-file `.provenance.json` records archive URL, byte offset,
compressed size, CRC and SHA-256. Ranged extraction checked the original
entry name, size and CRC; the complete 575 MB archive was not downloaded
or checksum-qualified. The repository's MIT code license does not relabel
the scientific data's license. Preserve the original publication notices.

```bash
allomt_data=/fast_data_2/MolI/allomt/local_data
allomt_run=$(mktemp -d)
export PYTHONPATH="$PWD/src:$PWD/examples"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python -B -S examples/plan_mechanism_measurement.py
python -B examples/compare_grb2_interventions.py predict \
    "$allomt_data/references/predictive_allostery" \
    --bibtex "$allomt_run/grb2-prediction.bib" > "$allomt_run/forecast.json"
python -B examples/compare_grb2_interventions.py evaluate \
    "$allomt_data/references/predictive_allostery" \
    --forecast devguide/validation/predictive_planning/grb2-forecast.json \
    --bibtex "$allomt_run/grb2-evaluation.bib" > "$allomt_run/evaluation.json"
python -B examples/compare_laci_transfer_blocks.py \
    "$allomt_data/references/independent_allostery/laci-compiled.csv" \
    --bibtex "$allomt_run/laci.bib" > "$allomt_run/laci.json"
python -B -S examples/compare_fast_site_methods.py "$allomt_data"
```

Apply the active host policy and bounds before provider runs. Inspect the
outputs and remove the owned scratch directory afterwards. Full saved
reports and bibliographies live in `replays/predictive-allostery/issue-93/`;
[site-inputs.json](validation/predictive_planning/site-inputs.json) pins the
reports used by the utility summary. Scientific and software credit remain
separate. Forecast mode does not credit held-out rank evaluation; evaluation
mode does not claim to have executed a GNM or fitted a thermodynamic model.

The [execution receipt](validation/predictive_planning/README.md) records
validation, provider provenance, failures and remaining CI scope.
