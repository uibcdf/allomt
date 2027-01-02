# Published PKA chemical-shift receiving

Owner: [MolI/allomt#96](https://git.uibcdf.org/MolI/allomt/issues/96).
Protocol frozen on 2026-12-31 after inspecting repository metadata and Readme,
before opening the numerical shift tables. Published qualitative conclusions
were already known: this is retrospective method receiving, not a blind test.

## Inputs and credit

Use the original [University of Minnesota deposit](https://doi.org/10.13020/7DB9-VD97)
by Veglia, Olivieri, Walker and Veliparambil Subrahmanian (2020), under
[CC BY 3.0 US](https://creativecommons.org/licenses/by/3.0/us/).
The corresponding original paper is [Olivieri et al. (2021)](https://doi.org/10.1038/s42003-021-01819-6).
The April correction is a separate publication, not the original method or data.
Retrieve the chemical-shift archive and Readme through the deposit's official
public DSpace bitstream API. Preserve their exact hashes, metadata and license.
Do not execute the deposited MATLAB scripts; AlloMT executes its own attributed
CHESCA composition using NumPy SVD and the original Selvaratnam et al. method.

## Frozen receiving rule

1. Inventory conditions and assignment formats. Use every available deposited
   condition separately within PKA-C and PKA-JC; compare constructs only on an
   identical condition panel. Report absent conditions, including ADP if missing.
2. Parse unambiguous backbone H/N assignments, retain deposited residue numbers
   and amino-acid identities, reject ambiguous/duplicate conflicting assignments,
   and retain missing assignments explicitly. Do not infer missing shifts.
3. Run signed H + 0.2 N CHESCA, absolute Pearson cutoff 0.98, zero minimum
   combined-shift range, and leave-one-condition-out diagnostics. All complete
   assigned profiles enter; no selection by the published direction of effect.
4. Use apo as the explicit SVD reference; subtract it from each other condition
   and center each contrast across residues. Retain all components, numerical
   rank, variance fractions, exclusions and reconstruction error. Never name an
   axis activation solely from loadings or from ligand occupancy.
5. Compare constructs only after assignment-number identity is documented. If
   mapping is unresolved, withhold residue-level cross-construct comparison and
   retain separate descriptive results. Different alignment anchors (PKA-C
   Ser262; PKA-JC Glu311) are an explicit cross-construct systematic limitation.
6. Report all-residue condition correlations as descriptive. Binding labels
   follow recorded ligand composition; activity labels stay unknown unless
   independently matched functional measurements exist. PKI is a pseudosubstrate
   inhibitor; ternary occupancy does not establish activation. A condition
   partition match is not causal proof, and whole-protein analysis does not
   replace a prespecified biologically justified residue-cluster analysis.
7. Do not fabricate independent NMR replicates or bootstrap residues as if they
   were experiments. Replicate uncertainty is demonstrated on analytic controls.
   Distinguish reproduction of a deposited panel from reproduction of paper
   figures that may involve unprovided data, filters or settings.

## Retention and reproduction

Exact input identities, parser decisions, execution commands and results will be
recorded in the R19 execution receipt. Raw inputs belong under
`references/pka_nmr/` in the [shared data root](shared_development_data.md);
portable protocol, parser and compact outcomes belong in Git. Dataset, original
scientific method and executed software receive separate Ackredit records.

## Receiving result

The [executed case](nmr_functional_validation.md#nmr-contracts-and-pka-case)
received all four conditions in three deposited representations. The short JC
panel has conflicting I/T identity at 48. The full JC panel has unrecognized
assignment strings, and 2/2/5/5 entries fail the apparent +55 short-to-full check.
These discrepancies remain uncorrected. Cross-construct residue comparison is
withheld; separate panel outputs and diagnostic exclusions remain available.
The raw material is unchanged. Derived analysis and exclusion records are
AlloMT's adaptations, not author-approved corrections of the CC BY data.

[R20](evidence_calibration.md#pka-correspondence-and-cluster-sensitivity) adds a
provisional subset supported by identity and exact duplicate-panel agreement.
This enables a shared-axis sensitivity analysis of 116 eligible residues.
Conflicting rows remain excluded and the full construct mapping remains open.
