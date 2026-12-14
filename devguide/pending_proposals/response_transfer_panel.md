---
summary: Test probe response transfer across published M4, mGluR2 and PKM2 backgrounds.
issue: MolI/allomt#34
status: active
opened: 2026-12-14
closed:
severity: medium
verification: inspected
area: [functional, scientific-design]
guard:
normative:
blocked_by: []
supersedes: []
---

# Test response transfer beyond Aurora A

## Question

Does carrying a measured probe effect between backgrounds improve on
predicting the target control alone? Exercise the [public operation](../response_scales.md)
on a signed response, a fraction and a turnover rate.
[Scope](https://git.uibcdf.org/MolI/allomt/issues/34)

## Design and limits

The [protocol](../validation/response_transfer_panel_protocol.json) fixes the
seven target rows and numerical forecasts before transcribing their exposed
measurements. Reuse published controls from existing studies. Keep all
backgrounds that fill the two gaps in the M4 dose series and all remaining
glutamate levels for each of the two mGluR2 modulators. Reverse the FBP
background for the existing PKM2 Phe comparison. Only compare like readouts
within each study. Adjacent data, controls and qualitative effects were
available. The exercise cannot establish blind or independent validation.

## Acceptance

Reproduce predictions without the outcomes. Score the separate observations
offline. Check the unchanged-control comparator, point decisions, sensitivity
to the reported spreads, boundary behavior and provenance in durable tests.
Retain misses and unscorable predictions.
