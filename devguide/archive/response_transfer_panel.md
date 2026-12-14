---
summary: Test probe response transfer across published M4, mGluR2 and PKM2 backgrounds.
issue: MolI/allomt#34
status: resolved
opened: 2026-12-14
closed: 2026-12-14
severity: medium
verification: reproduced
area: [functional, scientific-design]
guard: tests/test_response_transfer_panel.py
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

## Outcome

The [published comparisons](../response_transfer_panel.md) reproduce all
seven registered cases. Four cases have at least one transfer that improves
on the control and meets the point limit. None of those transfers stays
within the limit throughout the stated sensitivity analysis. The raw
negative MNI-137 predictions remain unscored. A control range reaching
zero blocks two odds intervals while still allowing point forecasts.

The [replay](../../examples/replay_response_transfer_panel.py) runs the
same public operation with and without ranges. The [execution record](../validation/response_transfer_panel_execution.json)
identifies the forecast and scoring revisions, data checks and environment.
The original studies and public interface are unchanged.
