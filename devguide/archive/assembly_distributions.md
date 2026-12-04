---
summary: Compare assembly distributions under matched and ordered allosteric exposures.
issue: uibcdf/allomt#16
status: resolved
opened: 2026-12-03
closed: 2026-12-03
verification: reproduced
area: [scientific-design, p09]
guard: tests/test_assembly_distributions.py
normative:
blocked_by: []
supersedes: []
---

# Allosteric control of assembly distributions

## What

Measure changes in the reported assembly distribution and test whether a
preceding intervention changes the response to the same added ligand.
[AlloMT #16](https://git.uibcdf.org/MolI/allomt/issues/16)

## How

Declare the assemblies, stoichiometries, shared sample conditions, normalized
fraction basis and denominator. Compare each supplied fraction and keep both
intervention histories. Use a difference of matched responses for the
conditional contrast.

## Why

Allosteric ligands can change both assembly occupancy and function within an
assembly. Signal fractions from native mass spectrometry report the detected
distribution on the assay's scale.

## What was refuted

A single comparison between apo and double-treated preparations cannot
resolve the effect of adding one ligand after the other.

## Scope and exclusions

Use supplied normalized distributions and enclosure bounds. The worked
example uses the human PKM2 native-MS signal fractions in Figure 4B, with
separate records for the plotted ligand addition orders. Association rates,
binding energies and functional claims require corresponding evidence.
[Primary figure](https://doi.org/10.7554/eLife.45068.015)

## Acceptance criteria

- Retain exact assembly identities, normalization, exposure order and inputs.
- Preserve missing estimates and classify available bounded contrasts.
- Reproduce the digitized PKM2 comparisons and test missing evidence and
  incompatible exposure histories.

## Technical closeout

Exact source `47d2c73` reproduced the three paired comparisons, both
conditional contrasts and the missing-assembly control. An independent
pixel and rational-arithmetic check confirmed all 15 fractions. The
tetramer signal response to Phe differed by about 0.277 between the
reference and the FBP-treated background. Withholding the reference dimer
preserved the tetramer shift and withheld total variation.
[Execution receipt](../validation/pkm2_assembly_distributions_execution.json)

The 176 scoped tests passed. The guard rejects comparisons across fraction
bases, tests exact exposure order and checks incomplete
distributions. The alternate-unit replay and the prior CaSR replay matched
their outputs byte for byte.
[Regression guard](../../tests/test_assembly_distributions.py)
