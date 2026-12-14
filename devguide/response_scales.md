# Does a probe effect transfer between preparations?

Use `allomt.compare_response_scales` when the same probe was tested in
two preparations. It checks whether the assay records match, then asks
which effect from the first preparation predicts the second response
within a tolerance you supply. Each prediction has its own verdict.

## Worked example

In this synthetic assay a probe raises a rate from 2 to 4 per second.
The second preparation starts at 6 per second. A constant increment
predicts 8 and a constant factor predicts 12. The fourth measurement is
12 per second. For this example the largest acceptable fold error is 1.1.

```python
from dataclasses import replace

from allomt import (
    FunctionalAssay,
    FunctionalReadout,
    ProbeResponse,
    ThermodynamicQuantity,
    compare_response_scales,
)

assay = FunctionalAssay(
    target="model receptor",
    endpoint="response rate",
    probe="probe at level 1",
    intervention="preparation change",
    conditions="same buffer and acquisition window",
    unit="1/s",
)
source = ProbeResponse(
    assay=assay,
    preparation="reference",
    normalization_id="calibration A",
    kind="positive",
    without_probe=FunctionalReadout(2, "1/s", "control A", (2, 2)),
    with_probe=FunctionalReadout(4, "1/s", "exposed B", (4, 4)),
)
target = replace(
    source,
    preparation="second",
    without_probe=FunctionalReadout(6, "1/s", "control C", (5.75, 6.25)),
    with_probe=None,
)
limit = ThermodynamicQuantity(1.1, "dimensionless")
forecast = compare_response_scales(source, target, tolerance=limit, error_metric="fold")
assert forecast.match.missing == ("target.with_probe",)
assert forecast.results["multiplicative"].prediction.value == 12

observed = FunctionalReadout(12, "1/s", "exposed D", (11.75, 12.25))
report = compare_response_scales(
    source, replace(target, with_probe=observed), tolerance=limit, error_metric="fold"
)
assert report.match.status == "compatible"
for scale, result in report.results.items():
    print(scale, result.prediction.value, result.error.bounds, result.status)
```

| Rule | Prediction in 1/s | Possible fold error | Status |
| --- | ---: | ---: | --- |
| Baseline | 6 | 1.880–2.130 | `outside_tolerance` |
| Additive | 8 | 1.424–1.581 | `outside_tolerance` |
| Multiplicative | 12 | 1.000–1.065 | `within_tolerance` |

The source intervals have zero width for this analytic example. Omit
bounds when the uncertainty is unknown. Giving a point both as a lower
and upper bound asserts an exact input.

## Establish comparability first

Each `ProbeResponse` holds two `FunctionalReadout` records with provenance.
The `preparation` identifies the condition that can change. In both assay
records, use `intervention` to name that planned contrast. Include the
probe level in `probe` and shared conditions such as the temperature,
measurement window and exposure protocol in `conditions`. The same
`normalization_id` must represent the same calibration and reference pool.
Only declare a match if the scientific definitions actually agree.

The returned `ResponseScaleComparison` retains both inputs. Its `match`
checks every `FunctionalAssay` field, including target, endpoint, site,
probe, intervention, conditions and unit, plus normalization and response
kind. Differences give `incompatible`, list the fields in `match.mismatches`
and leave `results` empty. Equal labels cannot verify experimental design.
For example, two different state reporters can both measure fractions.
Keep their endpoint definitions distinct.

Missing arms give `incomplete` and appear in `match.missing`. Any calculation
with sufficient inputs survives. For example, C and D alone can score the
baseline. Complete matched records give `compatible`, even when their
effects differ. The separate `contrast` retains the zero-margin result of
`assess_functional_modulation` on the original measurement scale.

## Declare the response kind

Use A and B for the source control and exposed observations, C and D
for their target counterparts. The baseline predicts C and has no effect
estimates. All kinds test an additive change. Their additional predictions
depend on the meaning of the endpoint.

| Kind | Valid measurements and bounds | Effect in source | Prediction for D |
| --- | --- | --- | --- |
| `additive` | Any finite measurement on an additive scale | B − A | C + B − A |
| `positive` | Strictly positive with a meaningful ratio | B / A | C × B / A |
| `fraction` | Dimensionless values in [0, 1] | odds(B) / odds(A) | Multiply odds(C) by the source odds ratio and convert back to a fraction |

For a fraction p, odds(p) = p / (1 − p). Convert odds r back with
r / (1 + r). An endpoint measured in dimensionless units may still be a
positive ratio or a signed score. Select `fraction` only for a genuine
fraction. A distance cannot be substituted for a population.

Read `source_effect` and `target_effect` from each `ResponseScaleResult`.
The keys are `baseline`, `additive` and, where applicable,
`multiplicative` or `odds`. For one pair, `pair.factor()` returns its
dimensionless factor or odds ratio. Use `inverse=True` for the reciprocal.
An unavailable factor returns `None`.

## Judge agreement with the target

Supply an explicit fixed `ThermodynamicQuantity` for `tolerance`.
The default absolute error |prediction − D| uses a nonnegative tolerance in
the assay unit. For positive responses, `error_metric="fold"` uses the
larger of prediction / D and D / prediction, with a dimensionless limit
of at least one. All rules use the same metric for that comparison.

The input bounds must jointly enclose the measurements for the intended
sensitivity analysis. Each transfer decreases with A and increases with B
and C. Its lower extreme uses high A, low B and low C. Reverse those
choices for its upper extreme. If the prediction and D intervals overlap,
the minimum possible absolute error is zero and the minimum fold error
is one. The calculation assigns no confidence level or covariance model.

| Status | Meaning |
| --- | --- |
| `within_tolerance` | The upper error bound is at or below the limit. |
| `outside_tolerance` | The lower error bound exceeds the limit. |
| `unresolved` | The interval crosses the limit or bounds are missing. Point errors remain available. |
| `missing_conditions` | A required observation is absent. |
| `outside_domain` | The raw prediction or its bounds leave the declared domain. The result retains the prediction without clipping or scoring it. |
| `undefined_odds` | A, B or C reaches 0 or 1, including through its bounds. D at a boundary can still score a valid prediction on the fraction scale, although the target odds ratio is unavailable. |

Invalid measurements, mixed units within a pair, invalid tolerances and
unrepresentable factors raise errors. Convert values and bounds to a
common explicit unit before building the readouts. The operation performs
no unit conversion or session configuration.

## Compare published backgrounds

The [M4, mGluR2 and PKM2 replay](response_transfer_panel.md) illustrates
three reasons to inspect the target control. A transferred increment can
improve a prediction while missing the limit. A finite point estimate
for odds can lose its interval when a control range reaches zero. A
turnover prediction can meet the limit while the control does better.

## Aurora A regression

The [Aurora A example](../examples/replay_aurora_a_response_scales.py)
retains its [registered point rule](aurora_a_response_scales.md). Its
two additive point errors exceed 1.5, while the ranges straddle 1.5.
The new interval verdict is therefore `unresolved` for the additive
predictions and `outside_tolerance` for the multiplicative predictions.
The original point decisions still stand.

[Public API tests](../tests/test_response_scales.py) ·
[Aurora A tests](../tests/test_aurora_a_response_scales.py) ·
[Execution receipt](validation/response_scales_execution.json)
