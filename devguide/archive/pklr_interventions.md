---
summary: Qualify human liver pyruvate kinase interventions for comparison with modeled communication.
issue: MolI/allomt#87
status: resolved
opened: 2026-12-30
closed: 2026-12-31
severity: medium
verification: reproduced
area: [communication, validation]
guard: tests/test_milestone_cases.py::test_pklr_masks_do_not_outperform_the_structural_controls
normative:
blocked_by: []
supersedes: []
---

# Test intermediate interventions in human liver pyruvate kinase

## What

[AlloMT #87](https://git.uibcdf.org/MolI/allomt/issues/87) identifies
experimental outcomes suitable for challenging model-based residue
nominations. Human liver pyruvate kinase (hLPYK, PKLR) has distinct
effector sites for FBP activation and alanine inhibition. Tang and
Fenton measured the effects of substituting alanine across the protein
on coupling to PEP, using apparent substrate affinity from initial
rates. Keep basal activity and saturation separate from the coupling
endpoint. [Tang and Fenton (2017)](https://doi.org/10.1002/humu.23231)

## How

The author-maintained version 4 workbook of PYK-SubstitutionOME is
public. On 30 December 2026 AlloMT received the original XLSX bytes and
verified the workbook and sheet metadata, without extracting variant
outcomes. The `hLPYK variants` sheet has a PMID column and separate
fields for Ka-PEP, Kix-FBP, Qax-FBP, Kix-Ala and Qax-Ala with associated
error columns. It includes multiple studies and wild-type references.
The normalized alanine-scan sheet and the workbook's published network
scores are derived summaries. Use the study-matched raw parameter rows
for the comparison. [Database paper](https://doi.org/10.1093/database/baad030) ·
[Version 4 workbook](https://github.com/djparente/PYK-DB/blob/main/PYKSubstitutionOME_Version_4_Released_Mar_29_2023.xlsx)

The verified bytes are in
`references/pyk_substitutionome/PYK-SubstitutionOME-v4.xlsx` under the
[shared AlloMT data root](../shared_development_data.md). The SHA-256 is
`eecff4b10ea39aeed45bb331c476980093eae7043a638688878521bc063cc329`.
AlloMT owns the retained copy. Review it when freezing the analysis
protocol or receiving a newer source version. Only the version 4 XLSX
workbook is needed for the biochemical table.

## Why

A later locked comparison can ask whether an in silico intermediate
perturbation identifies mutations that change effector–substrate coupling
while preserving activity. Keep FBP and alanine endpoints separate.
Measure available coverage and the magnitude of change relative to the
study's matched wild-type Qax. This controls a different source of
confounding from the [DL121 growth experiment](../dhfr_communication.md).

## What was refuted

CAGI4's public challenge page gives the assay definitions, but variant
data and the key require registration and acceptance of the data use
agreement. Its experiment 2 overlaps the Tang and Fenton alanine scan.
Johnson and colleagues already compared mechanical betweenness with that
scan using 4IMA. A reuse here can compare a different perturbation
criterion on known evidence. Independent validation outside this panel
requires a separate study. [CAGI4](https://www.genomeinterpretation.org/cagi4-pyruvate-kinase.html) ·
[Challenge analysis](https://doi.org/10.1002/humu.23222) ·
[Mechanical reanalysis](https://doi.org/10.1016/j.bpj.2019.03.026)

## Scope and exclusions

[4IMA](https://www.rcsb.org/structure/4IMA) is a C436M tetramer with FBP
and other ligands. [4IP7](https://www.rcsb.org/structure/4IP7) is an S12D
structure from the same associated study. Treat them as variant template
candidates with distinct chemistry. Resolve the sequence, assembly and
variant mapping using MolSysMT, and keep unmodeled positions and known
background differences visible. Freeze how any subunit paths are combined
before using the measured outcomes. Missing values, lack of activity,
lack of saturation and measured neutrality are separate observations.

## Acceptance criteria

Prepare the model and comparison before opening mutation outcomes. Fix
the protein/effector endpoint, perturbation rule, geometric controls and
uniform-contact control. Specify common coverage, the minimum gain and
how missing or inactive cases are retained. Credit the original assay,
the database, data inputs, software and any executed published criteria
through Ackredit. The input acquisition and metadata checks are complete.
The scoring and comparison against the mutation results remain open.

## Outcome on 31 December 2026

The [executed first comparison](../milestone_validation.md#pklr-intermediate-interventions)
uses the matched FBP–PEP assay and both tetramer templates. The masked
path scores do not clear the gain criterion in either template.
Only seven scored positions affect the 4IMA leading path cost.
The guard checks the declared endpoint, coverage and comparison with
unit current. A separate alanine-specific map can be studied later.
