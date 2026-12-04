# Measurement planning for unresolved allosteric decisions

Use `identify_measurement_gaps` on an `AllostericCandidateSelection`,
`AllostericDoseSelection` or `AssemblyCandidateSelection` to find the
requirements that still block a decision. Each gap retains the candidate,
exact exposure, objective, threshold, reason and available observation.
Missing controls and context mismatches remain inspectable.
[P06](PROPOSED_EXTENSIONS.md#p06--choose-informative-next-experiments-under-a-budget) ·
[AlloMT #11](https://git.uibcdf.org/MolI/allomt/issues/11) ·
[AlloMT #19](https://git.uibcdf.org/MolI/allomt/issues/19)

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

## Plan measurements for assembly candidates

The selector produces an `AssemblyMeasurementGap` for an unresolved
criterion on an unresolved exposure. Its `AssemblyMeasurementExposure`
holds the exact ordered reference and treated histories. Distinct doses
and orders of the same compound remain distinct. Each gap carries the
native match diagnostics and one or more requests.

| Request kind | Evidence to supply |
| --- | --- |
| `assembly_fraction` | A bounded fraction for the named state and requested arms. |
| `assembly_distribution` | A complete bounded distribution in the objective's basis for the requested arms. |
| `assembly_comparison` | A matched assembly comparison record to anchor a functional observation under the same histories. |
| `functional_readout` | A bounded readout for the declared assay, endpoint and exact requested arms. |
| `assembly_activity` | Compatible fixed-activity model evidence and any required per-state activities. An empty state list requests only the model declaration. |

For a missing or mismatched arm, the request retains the usable companion
arm. For an interval that crosses a threshold, it identifies observations
with uncertainty that contributes to that interval. A residual can
require functional readouts, calibrated distribution evidence and
assembly activities together. One measurement proposal can address
several gaps. Declare that coverage and experimental feasibility when
creating the costed proposal.
[Assembly selection](assembly_selection.md) ·
[Assembly function model](assembly_function.md)

### PKM2 planning replay

```bash
python examples/replay_pkm2_measurement_planning.py --output /tmp/pkm2-measurement-plan.json
```

The pinned Figure 1c replay gives FBP one outstanding criterion, turnover per
PKM2 subunit at matched vehicle and FBP exposures. The combined exposure
still needs both assembly criteria and matched turnover. With one bundle,
the plan chooses the matched FBP readings because they could resolve a
complete decision. With two bundles it adds the combined assembly-signal
measurement. With three it can evaluate every outstanding criterion. Bundle
costs and required precision are illustrative. The observed replicate
extrema describe the original data; a proposal supplies a new or otherwise
qualified bounded contrast for reassessment.

The replay feeds three labeled analytic turnover outcomes back into the
assembly selector. Intervals above, below and across the functional boundary
agree with the planner previews of eligibility, rejection and unresolved
evidence, respectively.
[Published PKM2 input](assembly_selection.md#replay-published-pkm2-gradient-profiles) ·
[Pinned evidence plan and controls](validation/pkm2_measurement_planning_protocol.json) ·
[Execution receipt](validation/pkm2_measurement_planning_execution.json)
