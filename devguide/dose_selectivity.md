# Allosteric selectivity at tested concentrations

Use `select_allosteric_doses` to select tested concentrations that meet the
target objective and the comparator receptor tolerances. Each compound retains
its assay profiles, compatibility findings and criterion decisions for every
requested point. The input grid determines the reported concentrations.
[P05](PROPOSED_EXTENSIONS.md#p05--selectivity-and-developability-as-explicit-design-objectives) ·
[AlloMT #10](https://git.uibcdf.org/MolI/allomt/issues/10)

## Declare the assays and concentration grid

Give each receptor context its own construct, endpoint, probe condition,
normalization and response unit. Use one explicit modulator concentration unit
across the grid. A `FunctionalContext` supplies at least one functional criterion
at every requested modulator concentration. Its `FunctionalDoseProfile` uses
exact probe and modulator concentrations for calculations on the contributing
assay arms or paired experiments.
[Functional context contract](archive/first_scientific_workflow.md#selecting-candidates-across-functional-contexts)

For a reported endpoint under a fixed probe, use
`FixedProbeResponseObjective` and `FixedProbeDoseProfile`. The profile contains
the assay identity and a map of modulator concentration to `FunctionalReadout`.
This supports values reported at an assay-specific probe level such as a
receptor's glutamate EC20. The criterion applies to the supplied endpoint,
including its original calibration.

```python
from allomt import AllostericDoseObjective, select_allosteric_doses

objective = AllostericDoseObjective(
    target_context="target",
    concentrations=(0.1, 0.3, 1.0),
    concentration_unit="uM",
    contexts={"target": target_goal, "comparison": comparator_goal},
)
report = select_allosteric_doses(
    {compound_id: {"target": target_profile, "comparison": comparator_profile}},
    objective=objective,
)
eligible = {row.candidate_id: row.eligible_concentrations for row in report.candidates}
```

The objective takes read-only snapshots of `contexts` and `target_states`.
To change a criterion, construct a new objective with
`dataclasses.replace(objective, contexts={**objective.contexts, "comparison": new_goal})`
and score the profiles again. The panel rejects earlier results when the
reference uses different criteria.

Use `target_states` to add a conformational objective at each dose that requires
it. Supply the corresponding evidence by compound and concentration in
`target_conformational`. At those doses the target uses the shared construct,
conditions and exact probe dose required by the joint selection contract.
Optional `selectivity_criteria` apply a signed difference of net modulation
between functional dose profiles, with a common calibration and endpoint.
[Joint selection contract](allosteric_selection.md)

## Interpret eligibility

A concentration is eligible when all its required intervals meet their
criteria. A definite failure takes precedence over an unresolved result.
Incompatible profiles retain their mismatch fields. Compatible profiles can
still lack a dose, an assay arm, a conformational comparison or usable bounds.
The report lists the exact evaluated points, and the supplied bounds determine
the uncertainty interpretation. A simultaneous confidence claim requires
bounds with coverage for that scope.

## Published mGluR2 and mGluR3 replays

For BINA, read three concentrations and normalized thallium flux responses
from the markers in Jin et al. Figure 1C. Each receptor uses its own
glutamate EC20 and response normalization. The illustrative goal requires
at least 60% of the glutamate maximum in mGluR2 and 0–35% in mGluR3.
Readable plot ranges include a two-pixel allowance on each edge and serve
as descriptive bounds. The dose and response values are approximate.
[Primary study](https://doi.org/10.1038/npp.2010.82) ·
[Figure 1](https://www.nature.com/articles/npp201082/figures/1)

| Approximate BINA concentration (µM) | Outcome | Evidence |
| ---: | --- | --- |
| 0.38 | Fails | The mGluR2 interval lies below the minimum. |
| 1.1 | Meets | The mGluR2 interval is above 60% and the mGluR3 interval is within 0–35%. |
| 3.3 | Unresolved | The error-bar caps for mGluR2 are obscured by the plotted marker. |

Removing the mGluR3 measurement at the approximately 1.1 µM point leaves that
decision unresolved. For MNI-137, the separate Thibado et al. source workbook
reports 100% inhibition in every recorded calcium readout at 10 µM for
mGluR2 (three values) and mGluR3 (five values). On the descriptive observed
ranges for this assay, mGluR3 exceeds the illustrative 35% inhibition limit.
[Primary study](https://doi.org/10.7554/eLife.67027) ·
[Pinned protocol](validation/mglur2_mglur3_dose_selectivity_protocol.json) ·
[Execution receipt](validation/mglur2_mglur3_dose_selectivity_execution.json)

Run the offline replay with AlloMT available.

```bash
python examples/replay_mglur2_mglur3_dose_selectivity.py /path/to/new-report.json
```
