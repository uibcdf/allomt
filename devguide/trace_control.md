# Does matching added stiffness make the responses closer?

**Only one of the three reporters comes closer to the explicit
ligand when reinforcement matches the added stiffness trace.**
For SBD2 319–392 the displacement gap shrinks slightly. It grows for
HiSiaP 58–134 and SBD2 369–451. These directions of change hold at
both cutoffs, with either occupied alternative and with either SBD2
span. The tighter match for 319–392 also occurs for most of its
controls.

This [follow-up](https://git.uibcdf.org/MolI/allomt/issues/53)
compares the original reinforcement I with the new control T. Both
use the same internal contacts. T uses the stiffness of the relaxed
ligand to set their strength, so it requires the explicit model. It
serves as a diagnostic. Experimental outcomes remain masked.

## Under the three reporter loads

The gap is the norm of the displacement difference between the
explicit ligand and the given reinforcement, divided by the norm
of the response of the receptor alone under the same forces.
The primary map uses occupied location A and the longer receptor
span. A positive difference means T is further from the ligand.
The two change columns use percentage points, calculated before
rounding. For each control panel take the median of its ten paired
changes.

| Reporter | Cutoff | Gap with I | Gap with T | Change | Control median change | Controls closer with T |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HiSiaP 58–134 | 12 Å | 10.25% | 16.72% | +6.47 | +5.08 | 0/10 |
| HiSiaP 58–134 | 14 Å | 9.83% | 15.68% | +5.86 | +3.46 | 0/10 |
| SBD2 319–392 | 12 Å | 9.68% | 9.40% | -0.28 | -1.05 | 8/10 |
| SBD2 319–392 | 14 Å | 8.79% | 7.95% | -0.84 | -2.05 | 10/10 |
| SBD2 369–451 | 12 Å | 8.40% | 11.61% | +3.21 | +1.36 | 3/10 |
| SBD2 369–451 | 14 Å | 7.56% | 11.17% | +3.61 | +0.44 | 4/10 |

Across all settings T moves closer on 8 of 20 reporter loads and
100 of 200 control loads. The counts for each reporter panel above
are unchanged in the sensitivity settings. The 220 comparisons reuse
the same positions and structures. They measure sensitivity, with
no independent replicates or estimates of significance.

## What changed in the displacements

The table gives the size of each intervention's change from the
bare receptor B, relative to B. C includes the mobile ligand. Each
cosine compares the change under a control to the change under C.
Each ceiling bounds the improvement in width prediction over that
control as a factor.

| Reporter | Cutoff | Size C | Size I | Size T | Cosine I | Cosine T | Ceiling I | Ceiling T |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HiSiaP 58–134 | 12 Å | 29.83% | 24.24% | 14.51% | 0.9490 | 0.9483 | 1.00504 | 1.01847 |
| HiSiaP 58–134 | 14 Å | 26.40% | 20.09% | 11.84% | 0.9466 | 0.9459 | 1.00637 | 1.01587 |
| SBD2 319–392 | 12 Å | 14.64% | 15.33% | 8.60% | 0.7923 | 0.7938 | 1.00601 | 1.00703 |
| SBD2 319–392 | 14 Å | 12.09% | 13.48% | 7.39% | 0.7689 | 0.7702 | 1.00483 | 1.00486 |
| SBD2 369–451 | 12 Å | 19.84% | 17.72% | 9.93% | 0.9061 | 0.9072 | 1.00154 | 1.01276 |
| SBD2 369–451 | 14 Å | 18.26% | 15.09% | 8.28% | 0.9144 | 0.9168 | 1.00215 | 1.01201 |

For every reporter setting the change induced by T is smaller than
the one induced by I. The difference in size from C grows. The
cosine shifts by at most 0.00254. For example, at HiSiaP 58–134
and 12 Å, matching the trace takes the control from 24.24% to 14.51%
while C reaches 29.83%. The control still points in much the same
direction.

SBD2 319–392 illustrates why the gap can shrink even though the
sizes diverge. At 12 Å the [size term](#how-to-separate-size-and-alignment)
increases by 0.00359, while the directional term decreases by 0.00413.
The second effect outweighs the first. At this load, the control
change falls from 15.33% to 8.60% of B. The angle factor
`1 − cos θ` falls only from 0.2077 to 0.2062. The weaker control
response accounts for most of the reduction in the directional term.

Use the [width bound](remote_pairs.md#how-the-bound-works) on the
same pair for each control R. For projected variances v, the largest
possible factor is `sqrt(max(v_C / v_R, v_R / v_C))`. Across all
20 reporter settings the largest bound against T is 1.01847, below
the original 1.02 margin even at a single cutoff. No additional
experimental extraction follows. The earlier exhaustive scan against I
remains intact. The check against T covers the fixed panels only.

## A control chosen from stiffness alone

Keep the [four structures, three reporters and 30 matched controls](remote_reporters.md)
from #50. All calculations use occupied receptor coordinates. B is
the receptor alone. C adds the mobile heavy atoms of the ligand and
allows them to relax. The two internal controls reinforce the same
existing contacts between receptor sites connected to the ligand.
The difference is the increment added to each spring.

Let L count unit springs crossing from receptor to ligand, and m count
the internal edges to reinforce. A spring between two receptor nodes
contributes at both ends to the trace of the stiffness matrix. One
end of a cross spring lies outside the receptor. Relaxation of the
ligand further reduces its contribution. Define t as the added trace
after relaxation, `trace(K_C − K_B)`, in normalized network units.

| Control | Extra weight per internal spring | Added receptor trace |
| --- | ---: | ---: |
| Original I | L / m | 2L |
| Matched T | t / (2m) | t |

The [protocol](validation/trace_control_protocol.json) fixes the
weight without using the displacements at the reporters. We check the
full stiffness increment against `(t / (2L)) (K_I − K_B)`. This catches
an accidental change in which contacts receive the extra weight.
Two matrices with the same trace can distribute stiffness differently
across positions and directions.

## How to separate size and alignment

Use the [common receptor frame](ligand_response.md#checking-the-receptor-frame).
For one pair the response is the displacement under opposing unit
forces along that distance. For all balanced loads together it is the
compliance matrix. Use Euclidean norms for vectors and Frobenius norms
for matrices.

For either reinforcement R, define the two changes from B and the gap
between models in units of the size of B.

```text
a = ‖R − B‖ / ‖B‖
c = ‖C − B‖ / ‖B‖
g = ‖C − R‖ / ‖B‖
```

Let θ be the angle between the changes R − B and C − B. The cosine
law gives an exact decomposition of the squared gap.

```text
g² = (a − c)² + 2ac (1 − cos θ)
```

The first term measures the cost of unequal response sizes. The
second would vanish for changes pointing in the same direction.
It can also decrease when one change becomes smaller, even if the
angle does not improve. Report the cosine separately to distinguish
these cases. If a change is zero, the cosine is undefined and the
size term accounts for the entire squared gap. The decomposition
describes the geometry of the response and cannot identify a cause.

## Response to all balanced loads

For the complete response operator the gap falls in ten of the
twelve comparisons. This includes loads near the ligand. Both
occupied alternatives give the same direction of change within
each span and cutoff. The table shows location A.

| Receptor span | Cutoff | Gap with I | Gap with T | Cosine I | Cosine T |
| --- | ---: | ---: | ---: | ---: | ---: |
| HiSiaP 1–306 | 12 Å | 12.03% | 12.65% | 0.7929 | 0.8000 |
| HiSiaP 1–306 | 14 Å | 12.44% | 11.77% | 0.7393 | 0.7475 |
| SBD2 255–484 | 12 Å | 1.14% | 1.00% | 0.7533 | 0.7557 |
| SBD2 255–484 | 14 Å | 1.06% | 0.89% | 0.7123 | 0.7159 |
| SBD2 255–481 | 12 Å | 8.46% | 7.54% | 0.7572 | 0.7597 |
| SBD2 255–481 | 14 Å | 8.61% | 7.13% | 0.7089 | 0.7125 |

The [terminal coverage effect](ligand_response.md#whole-receptor-and-terminal-coverage)
in SBD2 remains important. Its unoccupied dimer and occupied monomer
differ in assembly. These comparisons use isolated chains. The
overall improvement in SBD2 coexists with a larger gap at 369–451
in every setting.

## What remains open

Both controls use a uniform increment inside the footprint. Testing
two strengths leaves open what other weights could do. To isolate
the effect of placement in a future study, keep T's total trace and existing edges
fixed and redistribute weight using the local stiffness contributions
of the relaxed ligand. Specify the allocation and a control for it
before computing the responses. Keep the same loads, both earlier
controls and the experimental mask. [R15](METHOD_AUDIT.md) pauses
that follow-up while we test independent mechanisms.

## Reproduction

The [portable replay](../examples/compare_trace_control.py) reads
the [stored norms](validation/trace_control_norms.json) and earlier
model results. It needs only the Python standard library.
`operator` contains the norms of T − B and C − T. Each row of `loads`
holds the two author positions, the same two norms for the response
to their load, and the projected distance variance for T. The map
key identifies the last author position, occupied alternative and
cutoff in angstrom.

```bash
work=$(mktemp -d)
python -B -S examples/compare_trace_control.py "$work/report.json"
```

To verify the norms, use the [four structures](shared_development_data.md)
and the provider revisions in the [receipt](validation/trace_control_execution.json).

```bash
root=/fast_data_2/MolI/allomt/local_data
python -B examples/compare_trace_control.py "$work/checked.json" \
    --structures "$root/structures"
cmp "$work/report.json" "$work/checked.json"
```

With `--structures`, the [coordinate calculation](../examples/_ligand_response.py)
reconstructs all four networks, checks the #52 results, verifies the
new trace, norms and variances, then returns the report from the
stored inputs. Use new paths for both outputs. The
[tests](../tests/test_trace_control.py) cover zero changes, opposite
directions, paired medians, impossible projections, mismatched axes
and the sensitivity comparisons.
