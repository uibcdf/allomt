---
summary: Test for reduced allosteric sensitivity with matched probe-function controls.
issue: uibcdf/allomt#15
status: active
opened: 2026-12-03
closed:
verification: asserted
area: [scientific-design, p04]
guard:
normative:
blocked_by: []
supersedes: []
---

# Functional sensitivity to an allosteric intervention

## What

Evaluate whether an observed sequence variant weakens the functional effect
of a specific allosteric modulator while preserving unmodulated probe function.
[AlloMT #15](https://git.uibcdf.org/MolI/allomt/issues/15)

## How

Compare the change caused by one matched modulator exposure in the reference
and variant. Require a supported reference effect, directional loss and an
unmodulated probe response within tolerance. Optionally require a minimum
on a secondary probe-only endpoint.

## Why

A smaller functional change can accompany a direct shift in agonist potency
or a reduction in the receptor's unmodulated capacity. Both matter when
interpreting mutational effects for allosteric ligand design.

## What was refuted

Comparing treated constructs alone confounds the variant's probe-only offset
with the change attributable to modulator exposure.

## Scope and exclusions

Use supplied functional estimates at a matched exposure, including measured
readouts or reported summaries of a probe titration. The example uses the
human CaSR pEC50 and untreated maximum response at two allosteric exposures.
Curve fitting, binding estimates and therapeutic interpretation have separate
evidence requirements.
[Primary study](https://doi.org/10.1038/srep46355)

## Acceptance criteria

- Preserve the exact variant, matched assay and original source observations.
- Orient the contrast for positive and negative modulators and keep each
  threshold outcome and missing condition.
- Independently reproduce the CaSR contrasts and decisions.
