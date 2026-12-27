# Does the peptide explain the PDZ3 double-mutant contrast?

**The complex gives a consistent sign, but the contribution of the peptide
changes sign.** In PSD-95 PDZ3 bound to T-2F, matching peptide atoms
across variants accounts for the sensitivity to atom coverage. Changing
the coordinates of six wild-type residues also changes the receptor
baseline enough to reverse the inferred peptide contribution. The binding
measurements establish a switch in preference. These structures leave the
mechanism unresolved.

[AlloMT #43](https://git.uibcdf.org/MolI/allomt/issues/43) ·
[Plan before the additional comparisons](https://git.uibcdf.org/MolI/allomt/src/commit/e49db7da920790aff39d3b26cf86513bca2829fd/devguide/pending_proposals/pdz3_partner.md) ·
[Protocol](validation/pdz3_partner_protocol.json) ·
[Observations](validation/pdz3_partner_observations.json) ·
[Execution receipt](validation/pdz3_partner_execution.json)

## What did the experiments measure?

[McLaughlin et al., Fig. 4f and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3991786/)
give the dissociation constants for two alternative peptides measured by
fluorescence polarization. [Raman et al., Fig. 1B and supplementary code](https://ranganathanlab.org/wp-content/uploads/2018/03/Raman_Ranganathan_Cell2016.pdf#page=23)
confirm the assignment of the eight estimates. We use the series once.
Lower Kd means tighter binding.

| Variant | CRIPT Kd (µM) | T-2F Kd (µM) | T-2F / CRIPT | Free | CRIPT | T-2F |
| --- | ---: | ---: | ---: | --- | --- | --- |
| WT | 0.8 ± 0.09 | 36 ± 2.1 | 45.000 | [1BFE](https://www.rcsb.org/structure/1BFE) | [5HEB](https://www.rcsb.org/structure/5HEB) | [5HED](https://www.rcsb.org/structure/5HED) |
| G330T | 2.2 ± 0.33 | 1.8 ± 0.33 | 0.818 | [5HET](https://www.rcsb.org/structure/5HET) | [5HEY](https://www.rcsb.org/structure/5HEY) | [5HF1](https://www.rcsb.org/structure/5HF1) |
| H372A | 26.9 ± 6.3 | 1.9 ± 0.3 | 0.071 | Missing | [5HFB](https://www.rcsb.org/structure/5HFB) | [5HFC](https://www.rcsb.org/structure/5HFC) |
| G330T/H372A | 22.1 ± 2.6 | 0.5 ± 0.05 | 0.023 | Missing | Missing | [5HFF](https://www.rcsb.org/structure/5HFF) |

The last three columns refer only to this panel from
[Doyle et al.](https://doi.org/10.1016/S0092-8674%2800%2981307-0) and
[Raman et al.](https://doi.org/10.1016/j.cell.2016.05.047).
Keep the two free structures as inventory controls. Only T-2F has a full
structural cycle. Both binding cycles are complete.

For each observable use **D(x) = double − G330T − H372A + WT**.
On the log Kd scale this equals the natural logarithm of the observed
double Kd divided by the expectation Kd(G330T) × Kd(H372A) / Kd(WT).

| Contrast | Estimate | Range from the printed errors |
| --- | ---: | ---: |
| D(ln Kd) for CRIPT | −1.208 | −1.803 to −0.561 |
| D(ln Kd) for T-2F | +1.661 | +1.180 to +2.187 |
| T-2F minus CRIPT | +2.869 | +1.741 to +3.990 |

The double mutant binds CRIPT more tightly than the multiplicative
expectation and T-2F more weakly than that expectation. It still prefers
T-2F by a factor of 44.2. These are different comparisons. The ranges
test sensitivity to moving every measurement to either printed extreme.
They carry no confidence level. The replay retains the exact four
constructs used in each comparison, as required for
[mutation cycles](archive/mutation_rescue.md). The two peptides compete
for the same groove, so we do not treat them as a probe and a separately
bound modulator.

## What does the mechanical contrast include?

R is the dimensionless relative mean-square fluctuation of the Cα pair
330 and 372. For each deposited complex, B keeps the bound receptor
coordinates alone and C adds the mobile peptide to those same coordinates.
First subtract B from C in each variant. D(C − B) then measures how the
two substitutions depart from additivity in that change. It has no
conversion to Kd.

| 5HED loop | Peptide nodes | D(B) | D(C) | D(C − B) |
| --- | --- | ---: | ---: | ---: |
| A | Observed | +34.91493 | −2.29666 | −37.21160 |
| A | Shared | +34.91493 | −0.12641 | −35.04135 |
| B | Observed | −2.24572 | −2.32479 | −0.07907 |
| B | Shared | −2.24572 | −1.52562 | +0.72010 |

Each row holds for **both** receptor maps to within 10⁻⁸. All eight
combinations appear in the replay. The shared map retains 117 receptor
Cα atoms and 58 peptide heavy atoms. Only 5HED loses a receptor node,
residue 298. With loop A, matching peptide nodes alone moves D(C) by
+2.17025. The largest change is in WT, where C rises by 2.30993.
With loop B, the coverage effect is +0.79917. The interaction between
the two coverage changes is below tolerance in both cases.

In WT, the six consecutive Cα atoms at 329–334 have alternate locations
A and B with occupancies 0.45 and 0.55. Switch only that segment to B,
keeping the rest of the original selections. With all observed atoms
the WT receptor value changes from 61.42214 to 24.26149, while the WT
complex changes from 15.58444 to 15.55631. This explains why the complex
can give a stable direction even when the peptide contribution does not.
The switch is a coordinate sensitivity check. We assign no population
to either network.

**Remote functional support remains unresolved.** At 4.5 Å, residue
372 directly contacts the peptide in all seven observed complexes.
Residue 330 makes contacts in 5HED, 5HEY, 5HF1 and 5HFF. This definition
counts all observed peptide residues, including positions upstream of
the substituted peptide residue. Both endpoints are mutation sites.
The decrease in R on adding peptide in all seven complexes cannot
establish a remote response. For [#41](https://git.uibcdf.org/MolI/allomt/issues/41)
an independent reporter outside the interface would need a compatible
observable, matched variants and controls selected before scoring.

## Reproduce the comparison

The [portable example](../examples/replay_pdz3_partner.py) verifies
the two versioned inputs, recalculates the contrasts and writes a new
file. Run from the repository root with Python 3.11–3.14.

```bash
work=$(mktemp -d)
python -B -S examples/replay_pdz3_partner.py "$work/report.json"
```

For the [coordinate check](../examples/_pdz3_partner.py), keep the same
work directory. Use the [shared inputs](shared_development_data.md) or
a directory containing the nine original uppercase PDB IDs with lowercase
`.pdb` extensions. The protocol gives the RCSB URLs and SHA-256 digests.

```bash
structures=/fast_data_2/MolI/allomt/local_data/structures
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
    python -B examples/replay_pdz3_partner.py "$work/checked.json" --structures "$structures"
cmp "$work/report.json" "$work/checked.json"
```

MolSysMT selects structure zero, chain A amino acid Cα atoms and chain B
amino acid heavy atoms. Keep blank or A locations except in the loop
check. This excludes the B-only Cα at 297 in 5HEY and 298 in 5HFF.
Intersect author residue numbers and atom names separately by chain
across T-2F. BindingMT computes contacts using all retained amino acid
heavy atoms on both sides before matching coverage. Contact triples
give receptor residue, peptide residue and atom pair count.

ElastNetMT supplies Gaussian networks with a 7.8 Å cutoff, unit amplitude,
exponential decay length 1 Å, no periodic images and all positive modes.
Check one zero mode and verify every receptor pair against relaxed
reduction with reversed retention order. The replay compares R to the
frozen values within 10⁻⁸ and requires exact maps and contact counts.
After verification both commands score the same versioned observations.

The [provider control](https://git.uibcdf.org/MolI/allomt/issues/41#issuecomment-16901)
also reports a normalized quartet anchored at Ser320 with 330, 372 and
Asp332. Its complex contrast changes from −0.02694 to −0.00583 on the
two original maps. The replay uses the provider's quartet values directly
and recomputes only their contrasts. The separate developer check reproduced
the provider record byte for byte. The [receipt](validation/pdz3_partner_execution.json)
pins the local script and record by hash. This calibration makes no claim
about reproducing Figure 4 of [Senguler Ciftci and Erman](https://pubmed.ncbi.nlm.nih.gov/42827278/).
