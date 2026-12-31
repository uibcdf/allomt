# Do DHFR communication scores nominate light-sensitive residues?

[Contact screen](../examples/screen_dhfr_communication.py) ·
[Growth comparison](../examples/evaluate_dhfr_communication.py) ·
[Checks](../tests/test_dhfr_communication_study.py) ·
[Screen protocol #84](https://git.uibcdf.org/MolI/allomt/issues/84) ·
[Evaluation protocol #85](https://git.uibcdf.org/MolI/allomt/issues/85)

In the DL121 fusion, light changes the activity of DHFR through a LOV2
domain inserted between positions 120 and 121. McCormick and colleagues
measured growth in light and dark for a library of variants and measured
turnover on a selected purified subset. Use the growth readout as an
independent test of residue prioritization. It is relative to unmutated
DL121 and includes effects of activity, expression and other cellular
factors. The purified subset informs the interpretation of the proxy.
[McCormick et al. (2021)](https://doi.org/10.7554/eLife.68346)

## Prepare inputs

The files below are in the [shared AlloMT data root](shared_development_data.md).
Verify the hashes in the drivers when using copies from another host.
Both were acquired on 30 December 2026. AlloMT owns their local copies.
Review them when a new source revision or matched fusion structure
is considered for the comparison.

| Source | File relative to data root | SHA-256 |
| --- | --- | --- |
| [RCSB entry 1RX2](https://www.rcsb.org/structure/1RX2) ([PDB file](https://files.rcsb.org/download/1RX2.pdb)) | `structures/1RX2.pdb` | `9958d393f69be7a3eec019cb7caa33291e995feef8b3f670bfee42b0ec40ccd7` |
| [Figure 3 source data 1, version 2](https://cdn.elifesciences.org/articles/68346/elife-68346-fig3-data1-v2.csv) | `references/dhfr_dl121/elife-68346-fig3-data1-v2.csv` | `3830ffdd22bcaff64bc52f335d5b1955ca3901232f128169ed6d366bce3f9c4f` |

Run from the repository root using MolSysMT, ElastNetMT, NetworkX,
NumPy and PyUnitWizard. The bibliography commands use Ackredit.
`ALLOMT_DHFR_DATA` enables the live regression in the same environment.

```bash
export ALLOMT_DHFR_DATA=/fast_data_2/MolI/allomt/local_data
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
pdb="$ALLOMT_DHFR_DATA/structures/1RX2.pdb"
outcomes="$ALLOMT_DHFR_DATA/references/dhfr_dl121/elife-68346-fig3-data1-v2.csv"
PYTHONPATH=src python -B examples/screen_dhfr_communication.py "$pdb"
PYTHONPATH=src python -B examples/evaluate_dhfr_communication.py "$pdb" "$outcomes"
PYTHONPATH=src python -B examples/evaluate_dhfr_communication.py "$pdb" "$outcomes" --bibtex
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_dhfr_communication_study.py
```

## Screen the structure

Use chain A of the ligand-bound wild-type DHFR template, one Cα per
author position 1–159 and altloc A where supplied. This selection keeps
the protein geometry and removes ligands, solvent and any added
connections from the elastic model. MolSysMT found an atom named CA in
folate at 161, so bounds on the mapped residue axis explicitly exclude
it. MolSysMT tracks the group classification in
[#826](https://git.uibcdf.org/MolI/molsysmt/issues/826).
The retained chain maps to the measured panel except for residue 37,
Asp in the deposit and Asn in the library. The labeled substitutions at
37 are flagged as unavailable. No fixed nominee needed that position.

The primary setting uses an 8 Å Cα contact cutoff, all positive GNM
modes and Gly121–Asp27. Repeat at 7 and 9 Å and with Glu120 as source.
The graph represents the native DHFR backbone and contains no LOV2
domain. It does not resolve the structure of the fusion in either
light condition. Match the graph and contact eligibility between
[product paths](communication_routes.md) and [current](communication_flow.md).
Retain unit weights on the same edges as a geometry control.

In the primary model there are 737 eligible contacts for 159 nodes.
The strongest product takes 121 → 14 → 7 → 27. The largest current
scores occur at 24 (0.2674) and 25 (0.2065), both off that path.
There is at least one such disagreement among the five largest
current scores in all six settings. The identity of the leading
current node changes across settings. None of the six five-path
sets shares one terminal edge.

## Compare with measured variants

The primary setting and evaluation rule were fixed before ingesting
the version 2 table. This is a retrospective evaluation of published
data, with predictions calculated separately from the response values.

Use the reported mean relative growth rates in both conditions when all
replicates are available. Exclude wild-type and stop rows, missing and
null records, or variants at or below the D27N mean in either condition.
The signal at a position is the median absolute light-minus-dark
difference over at least five retained substitutions. Exclude
positions 27, 120 and 121 as anchors and keep the position 37 identity
exception visible. Of 3,339 rows, 1,495 substitutions survive these
checks and 140 positions meet the five-substitution minimum.

Compare the mean of five position medians from each nomination rule.
For path ranks, visit each ranked path from source to target and keep
the first appearance of each non-anchor intermediate. Compare to degree,
sum of distances to both ends, sum of graph hops to both ends and
current with unit contact weights. Keep nominees fixed when observations
are missing. A rule needs five resolved positions for a mean. The advance
criterion requires 5/5 for all rules and current at least 10% above every
baseline in the primary setting. It is a study-specific descriptive
margin, without a significance or calibration claim.

| Primary rule, 8 Å and 121 | Nominees | Resolved | Mean absolute effect in relative growth |
| --- | --- | ---: | ---: |
| Weighted current | 24, 25, 14, 13, 35 | 5/5 | 0.0043 |
| Ranked paths | 14, 7, 16, 20, 23 | 5/5 | 0.0041 |
| Unit-current control | 14, 24, 7, 13, 113 | 5/5 | 0.0044 |
| Degree | 4, 14, 42, 13, 41 | 3/5 | unresolved |
| Proximity to both ends | 15, 14, 7, 20, 13 | 5/5 | 0.0037 |
| Fewest total hops | 7, 14, 6, 8, 9 | 4/5 | unresolved |

Weighted current exceeded the path score by about 4.9% and trailed the
unit-current baseline by about 2.3%. The complete advance criterion is
unresolved because of missing coverage, and the resolved unit-current
comparison falls short of the margin. Across the six settings, weighted
current exceeds unit current in three, ties it in one and trails it in
two. Degree has only 3/5 coverage in each. The primary shortfall cannot be
repaired by selecting a better-scoring cutoff after evaluation.

The implementation records the structural data, the actual provider
software and the two network criteria. The evaluation adds the growth
table data and McCormick et al.'s relative growth contrast criterion.
The site median, five-site comparison and margin are local choices.
The structure-only run carries no credit for the growth data.
[Attribution](scientific_credit.md#which-references-appear)
