# Do weighted routes rank distal PDZ3–CRIPT coupling?

In this case, none of the correlation-weighted scores outranked every
geometry or contact-only control. At the primary 8 Å cutoff, contact-hop
count gave the highest rank association for CRIPT P−3. Cα distance led
for P−2. Both comparisons used the same 22 distal PDZ3 substitutions.
[AlloMT #100](https://git.uibcdf.org/MolI/allomt/issues/100) ·
[Frozen forecast](https://git.uibcdf.org/MolI/allomt/issues/100#issuecomment-24152)

## Question and inputs

Can a correlation-weighted network prioritize substitutions that change
the binding response to a specific perturbation in CRIPT? Use PSD-95 PDZ3
as an isolated domain. The two endpoints on six-residue CRIPT peptides are
P−3 (Gln) and P−2 (Thr). Each observed double-mutant cycle combines a
substitution in the domain and a substitution at one of these ligand
positions. The primary comparison is P−3. P−2 tests a second context.

- **Coordinates.** The observed PDZ3 chain A and CRIPT chain B in 1BE9.
  Chain B contains the five-residue tail KQTSV. The measured six-residue
  peptide has an additional residue. The measured reference is F337W,
  whereas the template has Phe337. The graph uses the deposited coordinates
  and one Cα per observed residue. Keep 337 outside the scoring set.
  [RCSB entry](https://www.rcsb.org/structure/1BE9)
- **Measurements.** The isolated-domain six-residue blocks on sheet
  `Dataset S1B (6 AA CRIPT PDZ)` from Laursen and colleagues. Use their
  reference averages and four Kd arms for each mutant cycle. These values
  come from binding kinetics, with author-reported fitting errors or
  variability where available. The study checked secondary structure
  of the mutants by circular dichroism. The earlier AlloMT PDZ3 case
  used a separate CRIPT selectivity dataset.
  [Primary article](https://doi.org/10.1073/pnas.2007201117) ·
  [Original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC7533695.1/pnas.2007201117.sd01.xlsx) ·
  [Earlier PDZ3 case](pdz3_partner.md)

## Freeze the structural forecast

Compute Cα contacts with MolSysMT and all positive GNM modes with
ElastNetMT. At each cutoff, AlloMT supplies eligible contacts and their
correlation-derived costs. Rank stronger coupling higher using five
structure-only scores.

| Score | Calculation |
| --- | --- |
| Weighted route | Negative minimum path cost with edge cost `−ln(abs(correlation))` |
| Weighted conductance | Inverse effective resistance with absolute correlations as conductances |
| Unit hops | Negative shortest contact-hop count on the same eligible graph |
| Unit conductance | Inverse effective resistance with conductance one on every eligible edge |
| Cα distance | Negative Euclidean distance between the peptide and receptor marker atoms |

Use 8 Å primarily, with 7 and 9 Å as declared sensitivities. The forecast
contains a score for each observed receptor position and peptide endpoint
without reading the workbook. Preserve the JSON and its digest before
starting evaluation. The input hashes and comparison protocol are
available in the issue. [Protocol](https://git.uibcdf.org/MolI/allomt/issues/100) ·
[Communication costs](communication_routes.md) ·
[Resistance distance](https://doi.org/10.1007/BF01164627)

## Join the experimental cycles

For each modeled substitution, verify the unmutated amino acid against
the template. Exclude any receptor residue with an observed heavy atom
within 4.5 Å of any observed peptide heavy atom. Exclude F400A from the
rank comparison because a result at that position was visible while
screening the paper. The report retains its observations. Use the same
distal positions for every predictor and cutoff.

Reconstruct the author's signed coupling using the workbook's formula.
It is `0.562 × ln(Kd_protein × Kd_peptide / (Kd_reference × Kd_double))`
in kcal/mol. All four affinities are in µM. The ratio is dimensionless.
Compare the ranks of the **absolute** observed couplings, since these
structural scores have no direction for the sign of a functional effect.
Report Spearman's rho with average ranks for ties. The cycles share
reference and single-mutant arms. Treat the associations as descriptive
and keep the two peptide contexts separate.

## Reproduce the case

Use Python 3.14 in the AlloMT development profile with MolSysMT, PyUnitWizard,
ElastNetMT, NetworkX, NumPy, SciPy and Ackredit. From the checkout root,
set `inputs` to the retained input directory or a directory containing the
two originals with the same names. Download links and digests appear in
the [execution receipt](validation/pdz3_cript/manifest.json). Use your own
temporary output directory.

```bash
inputs=/fast_data_2/MolI/allomt/local_data/references/pdz3-cript
output=$(mktemp -d)
export PYTHONPATH=src:examples
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

python -B examples/compare_pdz3_cript_coupling.py predict "$inputs/1be9.cif" \
  --output "$output/forecast.json" --bibtex "$output/forecast.bib"
sha256sum "$output/forecast.json"

python -B examples/compare_pdz3_cript_coupling.py evaluate \
  "$inputs/pnas.2007201117.sd01.xlsx" --forecast "$output/forecast.json" \
  --output "$output/evaluation.json" --bibtex "$output/evaluation.bib"
```

Read `observations` for source row numbers, the four Kd values, the
reported and reconstructed couplings, and exclusions. Read
`comparison` for the number of eligible observations and the rank
association and distinct score count for each method. The structural
bibliography records the coordinate deposit, GNM and network methods
and the executed providers. The evaluation bibliography records Laursen
and colleagues' experiment and cycle calculation, Spearman's method
and SciPy.

## Expected observations and limits

The graph has 120 Cα nodes and 576 contacts at 8 Å. The input contains
32 substitutions per peptide. All 32 P−3 and 31 P−2 cycles reconstruct
the printed couplings from their four Kd values. Eight reference-matched
residues directly contact the peptide. V328A has Ile rather than Val in
1BE9 and is excluded explicitly. F400A is prespecified as exposed and
also has an incomplete P−2 cycle. The same 22 positions survive in
each peptide context at every cutoff.

| Cutoff (Å) | Peptide | Weighted route | Weighted conductance | Unit hops | Unit conductance | Cα distance |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 8 | P−3 | 0.266 | 0.241 | **0.340** | 0.318 | 0.264 |
| 8 | P−2 | 0.375 | 0.145 | 0.315 | 0.023 | **0.414** |
| 7 | P−3 | 0.280 | 0.356 | 0.329 | **0.406** | 0.264 |
| 7 | P−2 | 0.379 | 0.196 | 0.347 | 0.071 | **0.414** |
| 9 | P−3 | 0.141 | 0.121 | 0.133 | **0.392** | 0.264 |
| 9 | P−2 | 0.400 | 0.249 | 0.153 | 0.163 | **0.414** |

At 8 Å the hop score gives only four distinct ranks for P−3 and
three for P−2. Weighted scores offer finer rankings with no demonstrated
advantage here. The six rows share a template and experimental arms.
This retrospective case tests one fixed graph model and an isolated-domain
construct. A rank association supports an ordering of observed coupling
magnitudes. Assigning a physical transmission route or transferring the
prediction to PDZ3–SH3–GK would require additional matched evidence.
