# How well does the TPX2 shift predict another Aurora A observation?

**Both point forecasts improved on their baselines and missed the chosen
accuracy limits.** Keep the additive shift as a comparator. The two results
do not justify using it as a general predictor. The original
[active-loop pilot](aurora_a_tpx2_pilot.md) remains specific to its reporter.

| Reserved observation | Baseline | Forecast | Observed | Baseline error | Forecast error | Maximum error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| DFG-in with ADP and TPX2 | 40% | 74% | 85% | 45 pp | 11 pp | 5 pp |
| FRET distance with phosphorylation and TPX2 | 34 Å | 52 Å | 54 Å | 20 Å | 2 Å | 1 Å |

Errors are absolute. A percentage point (pp) is 0.01 on the fraction scale.
The two rows measure different quantities. Neither measures catalytic activity.

## What was fixed before scoring

[Issue #31](https://git.uibcdf.org/MolI/allomt/issues/31) specifies the
comparisons, controls and limits. The [forecast commit](https://git.uibcdf.org/MolI/allomt/commit/3de2c446d92264d227e3681b6db6aaf555d50a20)
was on Forgejo at the time the two reserved figure labels were read. It
contains the [three inputs per comparison and both predictions](validation/aurora_a_transfer_protocol.json).
The [observations](validation/aurora_a_transfer_observations.json) were
added separately.

For each row, use the source measurements without and with TPX2 (A, B)
and the target without TPX2 (C). The baseline is C. Predict the target
with TPX2 as C + (B − A). Each prediction must beat C strictly and stay
within its own inclusive error limit. Both must pass. The assistant chose
five percentage points as half the pilot shift and one angstrom as one
printed increment. These exploratory limits have no established biological
or experimental significance.

The studies provide published measurements from a different group than
the pilot. They share investigators with each other. During screening the
direction of the combined ADP and TPX2 effect was visible. The earlier
[binding analysis](thermodynamic_coupling.md) used a different panel of
the FRET paper. Only the two numerical outcomes were withheld during this
exercise. A fully blinded replication of the original endpoint remains open.

## Read the labels and check the calculation

- **Infrared spectroscopy.** [Cyphers et al. (2017), Figure 1d](https://static1.squarespace.com/static/530562f9e4b06fd3c041e221/t/589919fbb8a79b6ede18b136/1486428669579/nchembio.2296.pdf#page=2)
  report DFG-in populations from representative Q185CN spectra at 25 °C.
  The nucleotide-free shift is 59 − 25 = 34 pp. Adding that shift to 40%
  with ADP predicts 74%. The observed shift with ADP was 85 − 40 = 45 pp.
  The 11 pp difference makes the choice of nucleotide condition relevant
  for this prediction.
- **Time-resolved FRET.** [Ruff et al. (2018), Figure 2b](https://cdn.elifesciences.org/articles/32766/elife-32766-v2.pdf#page=5)
  label single-Gaussian distance fits. Use the black and orange curves
  without nucleotide. The unphosphorylated shift is 50 − 32 = 18 Å.
  Adding it to 34 Å predicts 52 Å. The phosphorylated shift was
  54 − 34 = 20 Å. A distance center alone cannot identify a state fraction.
  Numerical labels from this figure are reported under
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## What rounding could change

Allow each of the four labels to vary by half its printed increment.
For observation D, the baseline residual is D − C and the transfer residual
is (D − C) − (B − A). The replay uses the four-condition subtraction in
`assess_functional_modulation` on each reporter's own scale.

| Reporter | Baseline residual | Transfer residual | Sensitivity of the accuracy decision |
| --- | ---: | ---: | --- |
| Infrared | +44 to +46 pp | +9 to +13 pp | Every value exceeds 5 pp. |
| FRET | +19 to +21 Å | 0 to +4 Å | The interval includes errors within and beyond 1 Å. |

The improvement survives rounding in both rows. The joint decision still
fails because the infrared result alone exceeds its limit throughout.
These ranges describe the resolution of printed labels. Experimental
variation and uncertainty in the fitted parameters remain unquantified here.

## Replay offline

Run from the checkout with new output paths. The first command needs only
the protocol. The second recomputes both forecasts before reading the
observations. If a row is missing, the joint verdict stays unset.

```bash
PYTHONPATH=src python examples/replay_aurora_a_transfer_validation.py forecast.json
PYTHONPATH=src python examples/replay_aurora_a_transfer_validation.py scored.json --score
python -m pytest --receptor=llm tests/test_aurora_a_transfer_validation.py
```

The [tests](../tests/test_aurora_a_transfer_validation.py) check the
printed values, all 16 rounding corners per comparison, missing observations,
unit mismatches, ties and the exact limits.
[Replay](../examples/replay_aurora_a_transfer_validation.py) ·
[Execution receipt](validation/aurora_a_transfer_execution.json) ·
[Shared source access](shared_development_data.md)

**Follow-up.** The [response scale comparison](aurora_a_response_scales.md)
reuses these data as development evidence and tests separate catalytic
forecasts. Independent confirmation still requires the same reporter,
contrast and exposure, including unrounded estimates and replicate uncertainty.
