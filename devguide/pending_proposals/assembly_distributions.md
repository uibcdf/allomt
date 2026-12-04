---
summary: Compare assembly distributions under matched and ordered allosteric exposures.
issue: uibcdf/allomt#16
status: active
opened: 2026-12-03
closed:
verification: asserted
area: [scientific-design, p09]
guard:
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
