# Which TPX2 effect carries over between Aurora A preparations?

**A constant increment came closest in both catalytic comparisons. Neither
rule met the accuracy criterion.** TPX2 produced a larger absolute increase
and a smaller relative increase in the target preparation in both studies.
The choice of measured quantity also matters. In the second study, accounting
for the ATP Michaelis constant brings two very different turnover factors
much closer together.

## Two forecasts per rate

For each study, A and B are the source rates without and with TPX2.
C is the target rate without TPX2. Predict D, the target rate with TPX2.
Use C as the baseline, C + (B − A) for a constant increment, and
C × (B / A) for a constant factor. No parameters are fitted.

| Published rate | A | B | C | Constant increment | Constant factor | Observed D |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AP phosphorylation, s⁻¹ | 0.010 | 0.50 | 1.0 | 1.49 | 50 | 2.3 |
| Apparent turnover, min⁻¹ | 0.0016 | 0.028 | 1.1 | 1.1264 | 19.25 | 1.9 |

- [Zorba et al. (2014), Figure 1B](https://doi.org/10.7554/eLife.02667.003)
  compare dephosphorylated and phosphorylated Aurora A using an activation
  segment peptide (AP) and TPX2(1–45). The rates come from the caption. The authors
  examined autophosphorylation separately. This comparison excludes their
  T288V control. The figure is available under a Creative Commons Attribution
  license.
- [Dodson and Bayliss (2012), Table 1](https://doi.org/10.1074/jbc.M111.312090)
  give apparent turnover estimates including a peptide-binding contribution.
  Here the source is T287A/T288A and the target is T287A with phosphorylated
  Thr288. Both Aurora A variants use the same TPX2(1–43) exposure from
  footnote b. Sequence and phosphorylation both change. We keep this
  sensitivity comparison separate and use the published per-minute scale.

The [issue](https://git.uibcdf.org/MolI/allomt/issues/32) records the rules.
The [forecast commit](https://git.uibcdf.org/MolI/allomt/commit/b4d93b4a9bf9ab7a06fcf1da2a3cea2d40919f18)
was on Forgejo before the exact values of D and their errors were read.
Both papers were already published. Screening disclosed roughly twofold
stimulation in the phosphorylated AP sample and a positive effect in the
second study. This prior exposure limits the independence of the evaluation.

## Score the forecasts

The fold error is the larger of prediction/observation and its reciprocal.
A perfect prediction scores 1. Each transfer rule had to beat both other
forecasts strictly and score at most 1.5 in each study. The assistant chose
this exploratory limit. It has no established biological significance.

| Endpoint | Baseline | Constant increment | Constant factor |
| --- | ---: | ---: | ---: |
| AP | 2.30 [1.75–3.13] | 1.54 [1.17–2.11] | 21.74 [8.53–68.57] |
| Apparent turnover | 1.73 [1.23–2.44] | 1.69 [1.20–2.39] | 10.13 [5.45–18.57] |

The point errors determine the verdict. Brackets show sensitivity when
each rate varies within its quoted error. These intervals assume a
rectangle of possible inputs, with no confidence level or covariance model.
The constant increment could meet the limit within those ranges. The
constant factor exceeds it throughout both ranges.

## Why the scale matters

In the AP study the rate before TPX2 is 100 times higher in the target.
An increment of 0.49 s⁻¹ on top of 0.01 s⁻¹ gives a 50-fold response.
Even the larger increment of 1.30 s⁻¹ on top of 1.0 s⁻¹ gives only a
2.30-fold response. A constant ratio would require the absolute increment
to grow in direct proportion to the baseline.

| Endpoint | Source increment | Target increment | Target minus source | Source factor | Target factor |
| --- | ---: | ---: | ---: | ---: | ---: |
| AP, s⁻¹ | 0.49 | 1.30 | +0.81 [+0.305, +1.315] | 50 | 2.30 |
| Apparent turnover, min⁻¹ | 0.0264 | 0.80 | +0.7736 [+0.2694, +1.2778] | 17.50 | 1.73 |

Both differences stay positive. The smallest source factors, 26.67 and
13.33, exceed the largest target factors, 3.13 and 2.44, respectively.
This arithmetic explains how the two descriptions can coexist. Identifying
the molecular cause requires further evidence.

### Post hoc check of ATP dependence

After scoring, we examined the ATP Michaelis constants in
[Dodson and Bayliss, Table 1 and equations 1 and 8](https://repository.icr.ac.uk/server/api/core/bitstreams/203f574a-c969-4262-b736-08d9d703fd88/content#page=4).
For the same paired measurements, the TPX2 factor in apparent efficiency
is the apparent turnover factor multiplied by the ratio of ATP Km before
and after TPX2. This calculation uses the authors' peptide-dependent
endpoint. It makes no assumption that Km measures binding affinity.

| Preparation | ATP Km without → with TPX2, µM | Turnover factor | Inverse Km factor | Apparent efficiency factor |
| --- | ---: | ---: | ---: | ---: |
| T287A/T288A | 157 → 76 | 17.50 | 2.07 | 36.15 [23.58–55.18] |
| T287A | 53 → 2.2 | 1.73 | 24.09 | 41.61 [26.67–66.00] |

In the second preparation the much larger decrease in ATP Km offsets
the smaller turnover factor. The efficiency factors are closer and their
ranges overlap. This is compatible with a similar change in apparent
efficiency. Overlap alone cannot establish equality. The Km entries and
the authors' interpretation were visible before this calculation. It
leaves the registered scores unchanged.

## Can the same rule explain the earlier state reporters?

These two results are retrospective. For each active fraction p, form
odds p / (1 − p). Multiply the odds at C by the ratio of the odds at
B and A, then convert the result back to a fraction. This uses the
complement of p only for the transformation and preserves the separately
fitted inactive population. The FRET distance has no probability scale.

| Reporter | Observed | Additive prediction | Odds prediction | Absolute errors, percentage points |
| --- | ---: | ---: | ---: | ---: |
| [TMR active loop](aurora_a_tpx2_pilot.md) | 86% | 87% | 83.34% | 1.00 and 2.66 |
| [IR DFG-in](aurora_a_transfer_validation.md) | 85% | 74% | 74.21% | 11.00 and 10.79 |

Changing scale does little for the IR discrepancy. Its TPX2 odds ratio
changes from 4.32 without nucleotide to 8.50 with ADP. The ranges from
label rounding are 4.12–4.53 and 8.01–9.03. The IR contrast changes
nucleotide, while the TMR contrast changes phosphorylation.

## What could connect population and activity?

A targeted search on 2026-12-12 used Aurora A, TPX2, K224C/S283C,
TMR, Q185CN, FRET, phosphorylation and catalytic activity. We looked
for an independent series measuring the same reporter and a rate across
all four conditions with matched preparations and comparable exposure.

- [Gilburt et al. (2017), Figure 1e](https://doi.org/10.1002/anie.201704654)
  compare labeled and unlabeled phosphorylated protein. This checks
  activity retention. The [2019 comparison](https://doi.org/10.1039/C8SC03669A)
  reuses the phosphorylated state estimates.
- [Ruff et al. (2018), Figure 2 supplement 1c](https://doi.org/10.7554/eLife.32766.007)
  check TPX2 activation of labeled and unlabeled material. Their
  [four-condition activity comparison](https://doi.org/10.7554/eLife.32766.004)
  uses Cys-lite protein. The FRET comparison measures distances in the
  absence of nucleotide, whereas the catalytic readout uses ATP.
- The [2025 TMR study](https://doi.org/10.1039/D4CC04524F) uses earlier
  Aurora A measurements to compare reporters. This supports a check on
  reporter interpretation and supplies no independent four-rate series.

The screened evidence cannot establish a rate per active molecule.
Dividing one paper's turnover by another's active fraction would mix
constructs and assay conditions. Prioritize paired estimates and their
uncertainties on the same preparation. Keep apparent turnover and
efficiency as separate outcomes in any subsequent prediction.

## Replay offline

From the checkout, use new output paths. Forecasting reads only the
[protocol](validation/aurora_a_scales_protocol.json). Scoring opens the
[observations](validation/aurora_a_scales_observations.json) and the
earlier fraction records. Only the original rate file is paired with
the [post hoc ATP data](validation/aurora_a_atp_context.json).

```bash
PYTHONPATH=src python examples/replay_aurora_a_response_scales.py forecast.json
PYTHONPATH=src python examples/replay_aurora_a_response_scales.py scored.json --score
python -m pytest --receptor=llm tests/test_aurora_a_response_scales.py
```

[Replay](../examples/replay_aurora_a_response_scales.py) ·
[Tests](../tests/test_aurora_a_response_scales.py) ·
[Execution receipt](validation/aurora_a_scales_execution.json)

The replay now uses [`compare_response_scales`](response_scales.md).
The historical receipt refers to its original source. Keeping the
predictions unrounded through error calculation changes four values
in the retrospective odds errors by less than 5 × 10⁻¹⁷ each. The
forecasts, registered rate scores and ATP calculation are unchanged.
[Replay comparison](validation/response_scales_execution.json)
