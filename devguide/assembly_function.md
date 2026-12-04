# Assembly redistribution and functional change

`assess_assembly_function` tests whether redistribution among measured
assemblies accounts for an observed change under a model with fixed
per-assembly activity. It keeps the functional observations, model,
assembly comparison and their compatibility checks in one result.
[Assembly distributions](assembly_distributions.md) ·
[AlloMT #17](https://git.uibcdf.org/MolI/allomt/issues/17)

## Declare compatible observations and an additive model

Start with an `AssemblyDistributionComparison`. Provide the functional
readouts in an `AssemblyFunctionalContrast` with the exact reference and
treated exposure histories. The functional context supplies target,
preparation, endpoint, unit and normalization. Include experimental
conditions that can affect either assembly or activity.

For a quantitative prediction, provide an `AssemblyActivityModel` with
one supplied activity for each state that could contribute to the change.
Use complete calibrated particle fractions for rates per particle or
calibrated subunit fractions for rates per member of the declared subunit
pool. The assay and model must share the same additive endpoint, unit and
population denominator. Relative signal can accompany the functional
evidence and receives an incompatible basis diagnosis when supplied
as a physical model weight.

```python
from allomt import assess_assembly_function

assessment = assess_assembly_function(
    comparison, observed=contrast, model=fixed_activities, residual_margin=1.0
)
```

The prediction is the sum of each assembly's fraction change times its
fixed activity. The activity is shared across the two conditions. The
implementation centers the activities with a common constant because
the total fraction change is zero. It propagates the supplied weight
and activity ranges conservatively. Those bounds require joint
coverage adequate for the intended interpretation.

The residual is the observed functional shift minus the predicted shift.
The result is `within_margin` if the residual interval lies within the
inclusive tolerance, `outside_margin` if it lies entirely beyond one
side, and `unresolved` if bounds overlap a boundary or required evidence
is missing. Incompatible contexts retain any available independent
contrast and suspend the residual calculation.

## Replay the published PKM2 comparison and matched controls

```bash
python examples/replay_pkm2_assembly_function.py --output /tmp/pkm2-assembly-function.json
```

The published kinetics use 5 nM PKM2, 2 µM FBP and 400 µM Phe under
the PEP titration conditions of Figure 3B. The plotted assembly comparison
uses native MS with 10 µM PKM2, 10 µM FBP and 300 µM Phe. The replay
retains the kinetic drop and unchanged plotted tetramer signal and marks
the comparison incompatible for a quantitative residual.
[Kinetics, Figure 3](https://doi.org/10.7554/eLife.45068.012) ·
[Assembly, Figure 4](https://doi.org/10.7554/eLife.45068.015)

The kinetic replay follows Table 3, which lists 356.7 s⁻¹ with FBP and
222.3 s⁻¹ with FBP plus Phe. The Results text cites 349.3 s⁻¹ for the
starting value in that comparison, and Table 3 assigns 349.3 s⁻¹ to
the apo row. The replay uses the table rows and treats their reported
spreads as descriptive ranges.
[Table 3](https://doi.org/10.7554/eLife.45068.011) ·
[Pinned observations](validation/pkm2_assembly_function_protocol.json)

The matched analytic controls independently change the functional readout
while holding the assembly prediction fixed. Their residuals exercise
all three margin outcomes.
[Execution receipt](validation/pkm2_assembly_function_execution.json)
