# Would different reporter positions distinguish the models?

**None of the 25,431 remote pairs can meet the specified gain at both
cutoffs.** This covers every pair in the primary HiSiaP and SBD2 maps.
The limiting comparison is against a receptor with reinforced contacts.
Against the geometry-only model, 751 HiSiaP pairs and 548 SBD2 pairs
clear the necessary bound at both cutoffs.

The [exploratory scan](https://git.uibcdf.org/MolI/allomt/issues/51)
keeps the [six earlier decisions](remote_reporters.md) fixed. We
[specified the search](validation/remote_pairs_protocol.json) before
projecting the other pairs. All experimental outcomes remain masked.

## How the bound works

Use the occupied receptor alone (B), reinforce its existing contacts
within the ligand footprint (I), or add the ligand as mobile heavy
atoms (C). Use the original unit cross weight. Model I spreads the
same cross-spring weight over existing internal edges. Each variance
describes motion along the line joining two Cα atoms. The predicted
width ratio is the square root of the variance relative to the
unoccupied reference.

The study requires a reduction in absolute log error of at least
`log(1.02)` against each baseline. For any measurement the reduction
against I is at most the absolute distance between the two log
predictions. Exponentiating gives a ceiling in factor units. For
variances `vC` and `vI` at fixed occupied coordinates, the factor is

```text
sqrt(max(vC / vI, vI / vC))
```

The unoccupied denominator cancels. The same calculation with `vB`
bounds the gain over B. For each pair take the smaller bound over
12 and 14 Å, then maximize over pairs. Taking two separate maxima
first could select different pairs. For the coordinate check, also
take the minimum over all applicable maps before comparing pairs.
The [common-noise argument](remote_reporters.md#could-any-observation-pass)
extends the exclusion to any shared backbone fraction between zero
and one under the independent additive model.

This is a necessary test. A surviving pair would still need a common
observation consistent with the unchanged baseline and error limit,
as well as a greater response than matched controls. All pairs failed
earlier, so none required those tests.

## Populations and results

Use the [same four structures](remote_reporters.md#which-pairs-are-remote).
Exclude any position with an observed heavy-atom contact within
4.5 Å or a direct ligand spring at either cutoff in either occupied
alternative. Count each remaining unordered pair once, including
sequence neighbours and previously studied pairs. This deliberately
includes positions for which labelling might be impractical.

| Primary map | Remote positions | Pairs | Pass B bound at both cutoffs | Pass I at 12 Å | Pass I at 14 Å | Pass both baselines at both cutoffs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HiSiaP 1–306 | 183 | 16,653 | 751 (4.51%) | 0 | 0 | 0 |
| SBD2 255–484 | 133 | 8,778 | 548 (6.24%) | 42 | 0 | 0 |

The distinction between the baselines matters even at a single
cutoff. Of the 42 SBD2 pairs passing the I bound at 12 Å, only 40
also pass against B there. At 14 Å the strongest I bound in the
primary map is 1.01293 for SBD2 and 1.01436 for HiSiaP, below 1.02.

The coordinate comparison uses both location choices in each state.
For SBD2, the unoccupied dimer and occupied monomer differ in
assembly. The calculations use isolated chains. Positions 482–484
are missing from one unoccupied chain, leaving 130 remote positions
and 8,385 common pairs. The 393 pairs absent from this comparison
remain in the primary denominator. Unoccupied alternatives affect
coverage but cannot change the bound when the occupied map is fixed.

| Common maps | Pairs | Pass B at both cutoffs | Largest I bound across cutoffs and maps | Largest bound requiring both B and I |
| --- | ---: | ---: | ---: | ---: |
| HiSiaP | 16,653 | 751 | 1.01377 | 1.01115 |
| SBD2 | 8,385 | 543 | 1.01293 | 1.01081 |

The [compact record](validation/remote_pairs_summary.json) gives
the maximizing positions and the numbers passing each combination
of cutoffs. Its `common` entry aligns pairs by author positions.
For example, in HiSiaP the maxima against I at 12 and 14 Å occur
at different pairs. The best simultaneous bound is smaller than
either separate maximum.

## What to investigate next

Changing the two positions alone cannot rescue this particular width
test. The result leaves open how much the two models differ in other
motions. Compare the receptor response after allowing the explicit
ligand to relax with the response to reinforcement under the same
perturbations. This could show whether the models are broadly similar
or whether projection onto a single distance loses their differences.
Keep any new observable separate from the six masked reporters.

## Reproduction

The [portable script](../examples/scan_remote_pairs.py) needs only
Python's standard library. It reconstructs the populations and
intersections from the compact counts and checks each maximum against
the decision threshold. For row-level verification, use the retained
compressed CSV in the [shared data root](shared_development_data.md).

```bash
work=$(mktemp -d)
root=/fast_data_2/MolI/allomt/local_data
python -B -S examples/scan_remote_pairs.py "$work/report.json"
python -B -S examples/scan_remote_pairs.py "$work/verified.json" \
    --table "$root/replays/remote_pairs/all_pairs.csv.gz"
cmp "$work/report.json" "$work/verified.json"
```

For a full [coordinate reconstruction](../examples/_remote_pairs.py)
use the provider revisions in the [receipt](validation/remote_pairs_execution.json).
The table contains one row per protein, span, occupied location,
author pair and cutoff. Columns B, I and C are projected variances
in the normalized network convention. The table stores eight decimal
places of precision. The reader verifies the decompressed CSV digest,
axis order, coverage and units.

```bash
python -B examples/scan_remote_pairs.py "$work/rebuilt.json" \
    --structures "$root/structures" --write-table "$work/pairs.csv.gz"
cmp "$work/report.json" "$work/rebuilt.json"
```

Omit `--write-table` to verify projections without retaining a new
table. All output paths must be new. The [tests](../tests/test_remote_pairs.py)
also cover synthetic pairs that pass only one cutoff, different
winners in different coordinates and a positive joint case.
