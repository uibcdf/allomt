# Conformational objectives for candidate selection

Use a declared population or kinetic goal to evaluate candidate exposures for
a defined receptor state. Each criterion uses a signed change after adding the
candidate. The selection retains the evidence and the outcome of every
criterion for each candidate.
[P05 objective](PROPOSED_EXTENSIONS.md#p05--selectivity-and-developability-as-explicit-design-objectives) ·
[AlloMT #8](https://git.uibcdf.org/MolI/allomt/issues/8)

## Declare criteria

Set a lower bound, an upper bound, or both. Population thresholds use
dimensionless fraction units. For example, an increase of at least ten
percentage points uses a minimum of 0.10. A kinetic criterion supplies the
exact `StateKineticContext` of a directed rate or a state dwell comparison and
uses its canonical unit of `1/s` or `s`. The state's definition and conditions
must match the design objective.

Build each candidate report with `assemble_conformational_design_evidence`.
When kinetic comparisons are available, use `attach_state_kinetics` to include
them. Pass a mapping from candidate ID to evidence to
`select_conformational_candidates`. The ID is the population intervention's
label, which can identify the exposure as well as the compound. The reference
and treated records preserve the matched observation conditions.
[Population evidence](state_populations.md#design-evidence) ·
[Kinetic evidence](state_kinetics.md#connect-kinetics-to-a-design-question)

```python
from allomt import (
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    select_conformational_candidates,
)

# context, dwell_context and candidate_reports come from the evidence for this question.
objective = ConformationalDesignObjective(
    context,
    (
        ConformationalDesignCriterion("dimensionless", minimum=0.10),
        ConformationalDesignCriterion("s", minimum=0.50, kinetic_context=dwell_context),
    ),
)
selection = select_conformational_candidates(objective, candidates=candidate_reports)
selection.selected
```

## Interpret the decision

| Criterion outcome | Evidence |
| --- | --- |
| `meets` | The whole supplied interval falls inside the required inclusive range. |
| `fails` | The whole supplied interval falls outside the required range. |
| `unresolved` | The interval overlaps a threshold, or the evidence is missing, incompatible, ambiguous or lacks bounds. |

A candidate meets the objective when every required interval meets its own
range. A definite failure takes precedence over other unresolved criteria.
Each outcome retains the original population, affinity, functional and kinetic
records provided for that candidate. Selection keeps candidate input order
and the criteria apply on their own scales. [Analytic controls](../tests/test_conformational_selection.py)

## Published mGluR2 example

The replay uses the mouse mGluR2 azi-CRD reporter in Liauw et al., with three
mean occupancies and SEMs for active conformation state 4 from Table 3. The
two interventions share the 1 mM glutamate reference. The software example
uses an illustrative objective of an increase of at least ten percentage
points. Each modulator retains its tested concentration.
[Published data](https://doi.org/10.7554/eLife.78982) ·
[Pinned protocol](validation/mglur2_conformational_selection_protocol.json)

The example propagates nominal 95% simultaneous intervals constructed with
Bonferroni-adjusted Student t bounds from the reported SEMs. Each summary
represents three independent experiments. The common reference enters the
interval family once. The estimates use the t-model approximation for
experiment-level uncertainty.

| Tested modulator | Change in active population, percentage points | Simultaneous range, percentage points | Outcome |
| --- | ---: | ---: | --- |
| BINA, 10 µM | +13.78 | [−7.92, +35.47] | Unresolved |
| MNI-137, 5 µM | −49.66 | [−68.61, −30.71] | Fails |

The BINA range overlaps the goal. The MNI-137 range lies fully below it.
The report returns an empty shortlist under this objective. An independent
calculation reproduced the ranges and decisions.
[Execution receipt](validation/mglur2_conformational_selection_execution.json)

With AlloMT and SciPy available, run the offline replay from the versioned
data summaries.

```bash
python examples/replay_mglur2_conformational_selection.py /path/to/new-report.json
```
