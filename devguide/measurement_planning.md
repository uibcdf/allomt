# Measurement planning for unresolved allosteric decisions

Use `identify_measurement_gaps` on an `AllostericCandidateSelection` or an
`AllostericDoseSelection` to find the requirements that still block a decision.
Each gap retains the compound, modulator concentration and unit, receptor and
assay or state context, threshold, reason and available observation. Missing
controls and context mismatches remain inspectable.
[P06](PROPOSED_EXTENSIONS.md#p06--choose-informative-next-experiments-under-a-budget) ·
[AlloMT #11](https://git.uibcdf.org/MolI/allomt/issues/11)

## Declare costed measurements

Describe each feasible measurement or group of jointly needed controls as a
`MeasurementProposal`. Link it to the gaps for which it would supply enough
compatible evidence to reassess the criterion. Supply a cost in the same
explicit unit as the budget. A shared assay can address several criteria or
exposures with a single cost. The source selection determines the full set of
unresolved requirements for planning.

```python
from allomt import MeasurementProposal, identify_measurement_gaps, plan_measurements

gaps = identify_measurement_gaps(selection)
# Use the compound identifier, concentration and context from the dose report.
(comparator_gap,) = (
    gap
    for gap in gaps
    if gap.exposure.candidate_id == compound_id
    and gap.exposure.concentration == concentration
    and gap.context_label == "comparator"
    and gap.reason == "missing_concentration"
)
proposal = MeasurementProposal(
    "matched_comparator_measurement",
    "Measure the comparator response with the declared probe and modulator doses.",
    cost=1,
    cost_unit="assay slot",
    gaps=(comparator_gap,),
)
plan = plan_measurements(
    selection, proposals=(proposal,), budget=1, cost_unit="assay slot"
)
```

The planner maximizes the number of exposures for which all remaining
requirements can be tested within budget. It then maximizes distinct gaps
covered. Ties favor lower total cost, fewer measurements and earlier input
proposals. The exact search tracks reachable coverage subsets and suits
focused sets of proposals. Use a common cost convention for the whole plan.

## Interpret the plan

Each exposure report includes the gaps covered by the chosen measurements and
the ones that would remain. `confirmation_covered` indicates that the portfolio
could test every outstanding criterion for that exposure. Failure of any
covered criterion would reject the exposure. `plan.assess_outcomes` accepts
explicit criterion outcomes and previews the resulting eligibility. A
measurement interval that still crosses a threshold remains unresolved.

The chosen portfolio scores declared coverage. Actual feasibility, precision
and coverage of the proposed measurements come from the study design. Evaluate
new measured data with the same scientific selection operation that produced
the original decision.
[Joint selection](allosteric_selection.md) · [Dose selectivity](dose_selectivity.md)

## BINA replays

For the dose study, withhold the published digitized mGluR3 readout at
approximately 1.1 µM. The planner chooses to recover that specific observation
under the illustrative one-unit budget. Restoring it recovers the eligible
dose. The separate unresolved mGluR2 interval at approximately 3.3 µM remains
in the report. [Dose replay](dose_selectivity.md#published-mglur2-and-mglur3-replays)

The joint study of BINA at 10 µM has two outstanding requirements. It needs a
compatible functional contrast at the declared exposure and an occupancy
interval that resolves the population threshold. A one-unit budget tests one
requirement. With two units, the plan can test both. If only the first
requirement passes, the outcome remains unresolved. If either fails, the
exposure is rejected. If both pass, the exposure qualifies. Costs are
illustrative and the joint outcomes are conditional.
[Joint replay](allosteric_selection.md#published-mglur2-replay) ·
[Pinned inputs and costs](validation/mglur2_measurement_planning_protocol.json) ·
[Execution receipt](validation/mglur2_measurement_planning_execution.json)

With AlloMT and the previous replay's SciPy dependency available, run the
offline example.

```bash
python examples/replay_mglur2_measurement_planning.py /path/to/new-report.json
```
