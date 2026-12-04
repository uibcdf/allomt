# Joint design decision validation

Use `evaluate_design_decision_panel` to assess a set of frozen allosteric
objectives on declared reference exposures. It evaluates the joint decision
and the functional-only baseline from the same checked evidence. The
baseline is the corresponding functional branch of each native joint report.
[P07](PROPOSED_EXTENSIONS.md#p07--calibrated-comparisons-and-a-scientific-validation-workbench) ·
[AlloMT #12](https://git.uibcdf.org/MolI/allomt/issues/12)

## Declare the panel

Each `DesignDecisionReference` has a case ID, a study or control group, the
candidate ID, an `AllostericDesignObjective`, a reference outcome and its
provenance and rationale. Declare the intended thresholds and reference
criteria before scoring. Use `unresolved` for a reference with insufficient
evidence to establish eligibility or ineligibility.

Pass the native `AllostericCandidateSelection` for each evaluated case. The
report must identify the frozen objective and the declared candidate. An
absent report is recorded as `not_run`. Pass
`DesignDecisionExecutionFailure` with a reason for a failed attempt.
[Joint selection contract](allosteric_selection.md)

```python
from allomt import evaluate_design_decision_panel

panel = evaluate_design_decision_panel(references, reports=reports_by_case_id)
panel.overall.joint.resolved_reference_coverage
panel.overall.joint.agreement_among_calls
```

The outcome matrix keeps all cases, including unresolved references,
abstentions and execution gaps. Coverage is the fraction of resolved
references with a definite call. Agreement is the fraction of definite
calls on resolved references that agree. Paired correctness uses cases
with a resolved reference and two definite calls. The paired summary also
records cases with a definite call from just one method or neither.

## Published P2X4 case

Priel and Silberberg report conductance and mean open dwell times in a
matched cell-attached preparation for human P2X4 with 0.3 µM ATP. The example
uses the conductance means and their reported errors as descriptive ranges.
It takes the observed range of the reported patch means for the dwell
intervals. The example applies a minimum increase of 1 pS in conductance
and 8 ms in open dwell time. Both criteria retain their original endpoints.
[Primary study](https://doi.org/10.1085/jgp.200308986) ·
[Frozen inputs and cases](validation/joint_design_decision_panel_protocol.json)

At 1.5 µM ivermectin, the descriptive change ranges are [2, 5] pS and
[9.2, 64.1] ms, both within the respective goals. At 0.3 µM ivermectin, the
open-dwell change is bounded above by 2.1 ms, which fails the dwell criterion.
The quantitative conductance summary is unavailable at this exposure.

## Coverage and abstention checks

The control cases withhold high-dose dwell data, apply a stricter dwell
criterion and exercise a conductance interval overlapping its threshold.
The prior mGluR2 case adds incompatible functional evidence.
[Prior mGluR2 case](allosteric_selection.md#published-mglur2-replay)

| Case | Reference | Joint | Functional only |
| --- | --- | --- | --- |
| P2X4, 1.5 µM | Meets | Meets | Meets |
| P2X4, 0.3 µM | Fails | Fails | Unresolved |
| P2X4, 1.5 µM with dwell data withheld | Meets | Unresolved | Meets |
| P2X4, 1.5 µM with an 80 ms dwell threshold | Fails | Fails | Meets |
| P2X4, 1.5 µM with a 3 pS conductance threshold | Unresolved | Unresolved | Unresolved |
| mGluR2 BINA, incompatible functional context | Unresolved | Unresolved | Unresolved |

On the four resolved cases, both methods make three calls. The joint method
agrees on three of three calls. The functional baseline agrees on two of
three. On the two cases where both make a definite call, both agree on one
case and only the joint method agrees on the stricter dwell case. These are
descriptive panel counts. The P2X4 controls share source measurements, and
their group remains visible alongside the published exposure cases.
[Execution receipt](validation/joint_design_decision_panel_execution.json)

Run the replay with AlloMT and the previous mGluR2 example's SciPy dependency.

```bash
python examples/replay_joint_design_decision_panel.py /path/to/new-report.json
```
