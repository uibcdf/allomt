# When does a probe effect carry over?

**The answer changes with the background, even for the same probe.**
At 300 nM LY2033298 the transferred iperoxo increment missed the M4
measurement by 3.01 assay points. At 3000 nM it missed by 27.87.
Across the seven comparisons, none of the transferred effects stayed
within the selected tolerance over the full sensitivity range.

## What was fixed before scoring

Each comparison uses four measurements from one assay. A and B are the
source without and with the probe. C and D are the corresponding target
measurements. The baseline predicts C for D. The alternatives transfer
the increment B − A, the factor B/A for turnover, or the odds ratio for
occupancy. See [the equations and domain rules](response_scales.md#declare-the-response-kind).

The [protocol commit](https://git.uibcdf.org/MolI/allomt/commit/0838d16bb4f08dd52bfd35ef4513d7a4d04a24a9)
reached the internal main branch before we read the seven numerical D
entries for this replay. These papers were public. Previous examples
used some of the controls and neighboring doses. Qualitative effects
were available during selection. Shared controls also link several
rows, so these cases cannot estimate an independent success rate.

The assistant chose illustrative limits before scoring. A transfer passes
the **point** test when its error is strictly smaller than the baseline
error and at most the specified limit. Two transfers can both pass.
For the separate **sensitivity** check, vary each input by one reported
SEM for M4 and mGluR2 or one printed spread for PKM2. Bound measured
fractions by [0, 1]. Keep predictions unchanged. The ranges describe
what those variations allow, without assigning a confidence level.
The interval verdict concerns the tolerance alone.

## M4 response to 1 nM iperoxo

The source response changed from −12.26 to 49.59 with no LY2033298.
The normalized BRET response can be negative or exceed 100. Its percent
label gives the reference for normalization. Only the additive rule
applies here. The error limit is five points of the iperoxo maximum.

| LY2033298 | C | C + B − A | Observed D | Baseline error | Additive error [range] |
| --- | ---: | ---: | ---: | ---: | ---: |
| 300 nM | 26.54 | 88.39 | 85.38 | 58.84 | **3.01** [0, 16.99] |
| 3000 nM | 66.36 | 128.21 | 100.33 | 33.97 | 27.87 [13.21, 42.54] |

The first point passes. Its range crosses the limit. The second
prediction improves on C, yet even the smallest error in the range
exceeds five points. The observed probe increment fell to 33.97 from
61.85 in the source. The comparison alone cannot identify the cause.
[Vuckovic, Wang, Pham et al., Figure 1 supplement 1B](https://elifesciences.org/articles/83477/figures#fig1s1)
provide these [workbook measurements](https://cdn.elifesciences.org/articles/83477/elife-83477-fig1-figsupp1-data1-v1.xlsx)
in rows 4 and 8, columns C–E, I–K and O–Q.

## mGluR2 state 4 occupancy

Read the state 4 fraction from the same azi-CRD reporter throughout.
Move the effect of 10 µM BINA or 5 µM MNI-137 from 1000 µM glutamate
to each lower concentration. The table reports fractions. The limit
is 0.05, or five percentage points. Bold errors pass the point test.

| Probe | Glutamate (µM) | C | Observed D | Baseline error | Additive error | Odds error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BINA | 15 | 0.40470 | 0.53688 | 0.13218 | **0.00558** | **0.02454** |
| BINA | 0 | 0.00792 | 0.02653 | 0.01861 | 0.11915 | **0.01172** |
| MNI-137 | 15 | 0.40470 | 0.01952 | 0.38518 | Invalid | **0.03133** |
| MNI-137 | 0 | 0.00792 | 0.00903 | 0.00111 | Invalid | 0.00840 |

At 15 µM glutamate, transferring the odds ratio improves both point
predictions. The possible errors span 0–0.21801 for BINA and
0.00788–0.06549 for MNI-137. Both straddle the limit. The additive
MNI-137 predictions are −0.09191 and −0.48869. Treating those as zero
would make an impossible prediction look accurate.

At zero glutamate, C is 0.00792 ± 0.00792. Both point odds predictions
exist, but the control range reaches zero. AlloMT requires interior
fractions for the odds calculation and returns `undefined_odds` for
both ranges. The baseline already meets the limit throughout both
ranges. This comparison concerns fitted occupancy only.
[Liauw et al., Table 3](https://elifesciences.org/articles/78982/figures#table3)
report the nine state 4 means and SEMs.

## PKM2 response to 400 µM phenylalanine

With 2 µM FBP, the reported turnover fell from 356.7 to 222.3 s⁻¹.
With no added FBP it fell from 349.3 to 324.7 s⁻¹. The paper reports
residual FBP in the preparation. The error is the larger of predicted
over observed turnover and its reciprocal. The limit is 1.5.

| Rule | Prediction (s⁻¹) | Fold error | Possible fold error |
| --- | ---: | ---: | ---: |
| Baseline | 349.30 | 1.076 | 1.000–1.297 |
| Increment | 214.90 | 1.511 | 1.045–2.455 |
| Factor | 217.69 | 1.492 | 1.116–2.001 |

The factor meets the point limit but loses to the baseline. Both
transfers remain unresolved over the sensitivity ranges. All four
measurements come from the kinetic assay. Assembly measurements and
catalytic efficiencies address different questions.
[Macpherson et al., Table 3](https://doi.org/10.7554/eLife.45068.011)
give the turnover values and [Figure 3B](https://doi.org/10.7554/eLife.45068.012)
identifies the exposures.

## Reproduce the comparison

Run from the repository root with AlloMT installed. The commands use
only versioned summaries and require new report paths.

```bash
python examples/replay_response_transfer_panel.py forecast.json
python examples/replay_response_transfer_panel.py scored.json --score
```

The first command reads only the [protocol](validation/response_transfer_panel_protocol.json).
The second also checks the [observations](validation/response_transfer_panel_observations.json).
Both check the calculated forecasts against the stored predictions.
Read `point_pass` and `range_status` separately. A null point verdict
identifies a baseline, a missing observation or an unscorable transfer.
The error unit follows the limit. The three source studies make the
summaries available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

[Replay](../examples/replay_response_transfer_panel.py) ·
[Tests](../tests/test_response_transfer_panel.py) ·
[Execution record](validation/response_transfer_panel_execution.json) ·
[AlloMT #34](https://git.uibcdf.org/MolI/allomt/issues/34)
