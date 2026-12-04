# Tested-dose selectivity validation

Use `evaluate_dose_selectivity_panel` to audit a tested-dose decision alongside
the target-only baseline from the same native `AllostericDoseSelection` report.
Each `DoseSelectivityReference` declares the case, group, source, expected
outcome, compound, exact concentration and frozen `AllostericDoseObjective`.
The objective retains the concentration unit, receptor constructs, probe
conditions, normalization and interval requirements.
[AlloMT #13](https://git.uibcdf.org/MolI/allomt/issues/13) · [Dose selection](dose_selectivity.md)

The baseline uses the primary receptor's decision including any declared
conformational requirements. The full decision uses every required comparator
and cross-context contrast as well. The same source reports support both.
An omitted evaluation counts as `not_run`. An attempted execution failure
retains its supplied reason. The returned case record retains the native
dose decision and matched assay evidence. The outcome matrices and paired
summaries follow the same denominators as the joint panel.
[Metric definitions](decision_panel.md#declare-the-panel)

```python
from allomt import evaluate_dose_selectivity_panel

panel = evaluate_dose_selectivity_panel(references, reports=reports_by_case_id)
panel.overall.selectivity.resolved_reference_coverage
panel.overall.target_only.false_selections
```

## GABA-A subtype comparison

The published controls use rat recombinant α1β3γ2, α2β3γ2 and α3β3γ2 receptors
expressed in oocytes. The readout is percent of each oocyte's control current
at its own GABA EC₃. The illustrative objective requires at least 160% in
α1β3γ2 and 85–145% in the α2β3γ2 and α3β3γ2 comparators. The input ranges
are descriptive envelopes of the published means and SEMs. A source entry
marked `ns` retains its qualitative result and supplies no quantitative
evidence for the tolerance.
[Ramerstorfer et al., Table 1](https://doi.org/10.1016/j.ejphar.2010.03.015) ·
[Frozen inputs](validation/dose_selectivity_panel_protocol.json)

| Compound | 0.1 µM | 1 µM | 10 µM |
| --- | --- | --- | --- |
| Zolpidem | Meets | Comparator activity | Comparator activity |
| Diazepam | Comparator activity | Comparator activity | Comparator activity |
| CL 218872 | Target response below goal | Unresolved α2 | Comparator activity |

Withholding α2 at the selective zolpidem exposure makes the full decision
unresolved while its full-data reference remains eligible. The other derived
control raises the α1 threshold to 180%, which the reported interval crosses.
The earlier BINA and MNI-137 cases provide separate mGluR groups.
[Earlier mGluR evidence](dose_selectivity.md#published-mglur2-and-mglur3-replays)

The panel contains 13 exposures or controls and 11 resolved references. Ten
of the resolved cases have a definite call from both methods. The full
selectivity decision agrees on all 10 paired calls and the target-only
baseline agrees on three. The baseline also calls the withheld comparator
case. These counts describe the frozen cases, including controls that reuse the published
GABA-A measurements. The group summaries retain that provenance.
[Execution receipt](validation/dose_selectivity_panel_execution.json)

Run the offline replay with AlloMT available.

```bash
python examples/replay_dose_selectivity_panel.py /path/to/new-report.json
```
