---
summary: Test population and exchange hypotheses on held-out Hsp90 videos.
issue: MolI/allomt#89
status: resolved
opened: 2026-12-30
closed: 2026-12-31
severity: medium
verification: reproduced
area: [communication, kinetics]
guard: tests/test_milestone_cases.py::test_hsp90_models_predict_heldout_videos_at_two_lags
normative:
blocked_by: []
supersedes: []
---

# Test population and exchange hypotheses on held-out Hsp90 videos

The [case guide](../milestone_validation.md#population-and-exchange-in-hsp90)
records the inputs, execution and applicable evidence of
[AlloMT #89](https://git.uibcdf.org/MolI/allomt/issues/89).

## Outcome

In four reserved Aha1 videos the population-only projection reduces mean Brier score at both lags relative to the unchanged model. The exchange-only model ties at one frame to display precision and gives a worse mean at four. The fitted rate sum changes little. The guard preserves the split and the discriminator. A functional ATPase forecast and comparison across independent experiments remain separate.
