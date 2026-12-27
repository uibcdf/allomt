# How much of the receptor response does one distance capture?

**The two models produce different displacements even when their
distance predictions are close.** Under the same forces at three
remote reporters, the gap between the displacement fields is 7.54%
to 10.25% of the response of the receptor alone. The direction read
by the reporter captures only 0.019% to 0.741% of the **squared gap**.
Most of the difference occurs at other atoms.

This [exploratory study](https://git.uibcdf.org/MolI/allomt/issues/52)
explains a limitation of the [distance scan](remote_pairs.md).
It leaves all six original decisions intact. The three remote
reporters and their 30 matched controls give 220 load comparisons
across 12 combinations of protein, span, alternate and cutoff.
Repeated settings test sensitivity. They contribute no additional
independent experimental observations.

## The three reporters

The table uses the full receptor span and occupied location A.
Each control column is the median for the corresponding ten pairs.
The gap compares the norm of the displacement difference to that of
the receptor alone. Visibility measures a fraction of the squared
difference. The two percentages have different denominators.

| Reporter | Cutoff | Gap | Control gap | Visible | Control visible | On other remote sites |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HiSiaP 58–134 | 12 Å | 10.25% | 9.84% | 0.303% | 0.053% | 23.01% |
| HiSiaP 58–134 | 14 Å | 9.83% | 9.24% | 0.733% | 0.144% | 21.33% |
| SBD2 319–392 | 12 Å | 9.68% | 7.16% | 0.270% | 0.385% | 51.67% |
| SBD2 319–392 | 14 Å | 8.79% | 7.97% | 0.288% | 0.811% | 53.76% |
| SBD2 369–451 | 12 Å | 8.40% | 8.06% | 0.019% | 0.097% | 44.93% |
| SBD2 369–451 | 14 Å | 7.56% | 8.59% | 0.075% | 0.106% | 44.96% |

The two interventions change the receptor response in similar
directions. Across the 20 reporter settings their cosines range
from 0.768 to 0.949. The gap exceeds the matched median throughout
for HiSiaP 58–134 and SBD2 319–392. For SBD2 369–451 it falls below
the median at 14 Å in every map. Only HiSiaP has a visible fraction
above the matched median at both cutoffs.

Across these settings, 98.92% to 99.68% of the squared gap lies
outside the two loaded positions. Restricting that count to other
[remote positions](remote_pairs.md#populations-and-results) gives
21.32% to 54.16%. The latter share exceeds the control median in
only two settings. Many coordinates contribute to the total. A small
projection onto a single direction alone cannot establish a special
communication pathway, experimental detectability or an advantage
for either model.

## What the comparison measures

Start from the [frozen panels](remote_reporters.md). Each of three
reporters has ten controls matched on geometry. Reuse the occupied
receptor alone (B), the receptor with reinforced contacts inside
the footprint (I) and the receptor with a mobile heavy-atom ligand
(C). Keep the unit cross weight, all positive modes and both cutoffs.
The [protocol](validation/ligand_response_protocol.json) fixes the
comparisons. The experimental outcomes remain masked.

For a model with stiffness matrix `K`, let `G` be its compliance on
the receptor. A balanced force `f` produces the displacement `x = G f`
in normalized network units. Remove translations and rotations of the
receptor in all three cases. Compare the two changes from B and the
gap between C and I relative to the size of B.

| Quantity | All balanced loads | One reporter or control |
| --- | --- | --- |
| Response | Compliance matrix G | Displacement vector x |
| Size | Frobenius norm | Euclidean norm |
| Relative gap | ‖G_C − G_I‖ / ‖G_B‖ | ‖x_C − x_I‖ / ‖x_B‖ |
| Alignment | Cosine between G_C − G_B and G_I − G_B | Cosine between x_C − x_B and x_I − x_B |

Squaring the matrix norm sums squared responses over an orthonormal
basis of balanced receptor loads. This includes forces near the ligand.
It measures overall separation and gives no guarantee for any one load.

For each pair, pull the two Cα atoms apart along their joining line
with equal and opposite unit forces. This gives zero net force and
torque. The product `f · x` equals the projected distance variance `v`
from the earlier calculation. With `d = x_C − x_I`, the component of
the difference along the unit load is `(v_C − v_I) / √2`. The fraction
of squared displacement difference along this line is

```text
visible_fraction = (v_C − v_I)² / (2 ‖d‖²)
```

The factor of two comes from the two unit forces. The remaining
fraction includes other directions at the two loaded sites and all
motion elsewhere. `other_fraction` counts the share on all other
sites. `other_remote_fraction` counts only the subset also clear of
contacts and direct springs in every occupied map. All three fractions
use the full squared gap as denominator. A zero gap leaves these
fractions undefined. Either zero change leaves the cosine undefined.
A median requiring an undefined entry remains undefined.

## Whole receptor and terminal coverage

At location A the following values compare the complete response
operators in normalized units. The two SBD2 spans come from the
earlier [chain comparison](remote_reporters.md#which-pairs-are-remote).
The unoccupied dimer and occupied monomer differ in assembly. These
are exploratory isolated-chain results.

| Receptor span | Cutoff | Size of B | Size of C − I | Relative gap | Change cosine |
| --- | ---: | ---: | ---: | ---: | ---: |
| HiSiaP 1–306 | 12 Å | 9.198 | 1.107 | 12.03% | 0.793 |
| HiSiaP 1–306 | 14 Å | 4.346 | 0.541 | 12.44% | 0.739 |
| SBD2 255–484 | 12 Å | 87.816 | 0.999 | 1.14% | 0.753 |
| SBD2 255–484 | 14 Å | 42.440 | 0.452 | 1.06% | 0.712 |
| SBD2 255–481 | 12 Å | 11.568 | 0.978 | 8.46% | 0.757 |
| SBD2 255–481 | 14 Å | 5.220 | 0.449 | 8.61% | 0.709 |

The small relative gap for the longer SBD2 span depends strongly on
terminal coverage. Removing positions 482–484 changes the absolute
gap by less than 3% in either alternate at either cutoff. The size
of B falls by more than a factor of seven. The gap relative to B for
each of the two reporter loads changes by less than 0.06 percentage
points on cropping. The whole-receptor comparison alone would
misrepresent the loads at those specific sites.

## Why the same spring budget gives different stiffness

Each unit cross spring contributes one unit to the trace of the
receptor stiffness with the ligand fixed. A spring between receptor
positions contributes at both endpoints. For L cross springs, the
earlier reinforcement therefore adds 2L to the trace. After relaxing
the ligand, C retains 94.01% to 96.10% of L, or 47.01% to 48.05% of
the increment for I. This trace sums stiffness over receptor
coordinates. The response to a particular force also depends on
the directions of those constraints.

For the next comparison, define a second reinforcement control.
If the relaxed increment is T and the footprint contains m internal
edges, add T / (2m) to each edge weight. This matches the trace
without fitting to the reporters. Compare the gap and alignment for
both controls on the same panels to see what persists after matching
the trace. Keep the earlier width margin specific to the original
observable.

## Checking the receptor frame

ElastNetMT relaxes the ligand with `reduce` and supplies the
effective receptor stiffness K_C. Diagonalizing the reduced matrix
directly was slow with the local debug build. For all maps we used
the equivalent compliance in a common receptor frame. Let
`P = K_B G_B` project out the six receptor rigid motions. If H is
the receptor block of the full complex compliance, the required
solution is

```text
G_C = P H Pᵀ
```

The input projection gives a force with zero net force and torque
on the receptor. The ligand has no applied force, so its equilibrium
displacement is the relaxed solution. The output projection removes
the rigid movement of the receptor relative to the complex frame.
The raw block H alone retains that frame dependence.

We checked that the stiffness times compliance equals P for each
model and that the stiffness annihilates the removed motions. Every
load recovered the applied forces and every projected response
reproduced its earlier variance within 10⁻⁸. A direct calculation
with the reduced inverse on HiSiaP 306.A.12 agreed within 3 × 10⁻¹⁴
for the operator and all eleven sets of displacement norms.

## Reproduction

The [portable example](../examples/compare_ligand_response.py) uses
only the standard library. It checks the input digests and combines
[response norms](validation/ligand_response_norms.json) with the
[original variances](validation/remote_reporters_mechanics.json).
Map keys give the final author position, occupied alternate and cutoff
in angstrom. Each `operator` lists the norms of B, I − B, C − B and
C − I. Each load row gives the two author positions, the same four
norms for the resulting displacements, then the norms of C − I on all
other sites and on other remote sites.

```bash
work=$(mktemp -d)
python -B -S examples/compare_ligand_response.py "$work/report.json"
```

For the [coordinate check](../examples/_ligand_response.py) use the
four PDB files in the [shared data root](shared_development_data.md)
and the provider revisions in the
[execution record](validation/ligand_response_execution.json).

```bash
root=/fast_data_2/MolI/allomt/local_data
python -B examples/compare_ligand_response.py "$work/checked.json" \
    --structures "$root/structures"
cmp "$work/report.json" "$work/checked.json"
```

With `--structures` the script verifies each norm and trace before
returning the same report from the stored values. Both output paths must be new.
The [tests](../tests/test_ligand_response.py) cover a difference fully
visible along the load, a transverse difference at the loaded sites,
a difference elsewhere and zero change.
