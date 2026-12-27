# Does the TPX2 population shift transfer across Aurora A phosphorylation states?

**Decision for this reporter.** Keep the TPX2 shift as the working estimate
for this comparison. Carrying it across preparations predicts **87%** active
loop, one percentage point above the published 86%. Using phosphorylated
apo alone predicts **77%**, nine points below the observation. The data
leave the size and sign of any change in the TPX2 effect unresolved.

## What the reporter measured

The endpoint is the fitted fraction of human Aurora A molecules assigned
to a loop conformation by the K224C/S283C TMR reporter. The two preparations
differ in phosphorylation. Each has an apo observation and one with
5 µM TPX2(1–43). The active-loop assignment is the primary endpoint.

| Fitted population | Unphosphorylated apo | Unphosphorylated with TPX2 | Phosphorylated apo | Phosphorylated with TPX2 |
| --- | ---: | ---: | ---: | ---: |
| Active loop | 46 ± 2% | 56 ± 4% | 77 ± 1% | 86 ± 2% |
| Inactive loop | 52 ± 1% | 46 ± 2% | 23 ± 1% | 14 ± 2% |

Values and fitting errors are from [Gilburt et al., Chemical Science
(2019), Table 1](https://pubs.rsc.org/en/content/articlepdf/2019/sc/c8sc03669a#page=4),
adapted under [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/).
The phosphorylated entries reuse [Gilburt et al. (2017), Figure 2 and
Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5601181/). Count them
once. The unphosphorylated fits sum to 98% and 102%. Preserve the fitted
values separately and treat the inactive loop as a consistency check.

## Compare two estimates before scoring

The example reads the unphosphorylated estimates from the pinned
[earlier receipt](validation/aurora_a_population_execution.json). It
recomputes each TPX2 shift with `compare_state_populations`. Both
predictions exclude the phosphorylated TPX2 fit. The first uses the
phosphorylated apo fraction. The second adds the unphosphorylated shift
to that fraction. For the active loop this gives 77 + (56 − 46) = 87%.

The residual is observed minus predicted. For the transfer estimate this
is the TPX2 shift in the phosphorylated preparation minus that in the
unphosphorylated preparation. The replay uses the four-observation
arithmetic of `assess_functional_modulation` on the fitted fraction scale.
The calculation has no activity, binding or kinetic measurements as inputs.

| Loop | Estimate | Predicted fraction and range | Observed minus predicted, percentage points |
| --- | --- | ---: | ---: |
| Active | Apo alone | 77% [76, 78] | +9 [+6, +12] |
| Active | Transfer the shift | 87% [80, 94] | −1 [−10, +8] |
| Inactive | Apo alone | 23% [22, 24] | −9 [−12, −6] |
| Inactive | Transfer the shift | 17% [13, 21] | −3 [−9, +3] |

Each range uses the extremes allowed by the reported fitting errors. For
example, the predicted active fraction ranges from 76 + 52 − 48 = 80%
to 78 + 60 − 44 = 94%. Subtracting these bounds from the observed 84–88%
gives −10 to +8 percentage points. This descriptive calculation assumes
no joint confidence level. The wider transfer range reflects the use of
three inputs. Judge the point errors and ranges together.

**Interpretation.** Both preparations show an increase in the active
fraction with TPX2. The baseline residual excludes zero. The transfer
residual spans zero, so the comparison cannot establish equivalence or
resolve a difference in the shifts. The endpoint differs from the
paper's equilibrium-constant ratio. The result concerns one concentration
and one reporter. The fourth value was already published when the
comparison was chosen, so this is a retrospective check.

## Reproduce and challenge the result

Run from a checkout with AlloMT importable. Both commands use versioned
inputs and require a new output path. The JSON retains dimensionless
fractions, bounds, contexts, input hashes and provenance.

```bash
python examples/replay_aurora_a_tpx2_pilot.py masked.json --withhold
python examples/replay_aurora_a_tpx2_pilot.py scored.json
```

In the masked report, both estimates stay fixed and both residuals are
absent with `missing_conditions`. The tests also change the fourth value
to check that the conclusion can change without moving the prediction.
In the scored report, `residual_direction` describes the observation
relative to the prediction. For example, `increased` for the active-loop
apo baseline means that this baseline underestimates the observation.
[Protocol](validation/aurora_a_tpx2_pilot_protocol.json) ·
[Replay](../examples/replay_aurora_a_tpx2_pilot.py) ·
[Tests](../tests/test_aurora_a_tpx2_pilot.py) ·
[Execution](validation/aurora_a_tpx2_pilot_execution.json)

**Follow-up.** The [two additional comparisons](aurora_a_transfer_validation.md)
improved on their baselines but missed the prespecified error limits.
Independent confirmation with this same reporter remains open. A question
about catalytic output requires a matched activity measurement.
The [peptide comparison](aurora_a_partner.md) finds a direct network
contact between Ser283 and TPX2 Lys39 at 10 Å. It therefore uses a
different primary pair to examine a remote mechanical response.
