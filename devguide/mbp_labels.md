# Can probe mobility explain the broadening in MBP?

The primary model moves the probe centres **4.79 Å farther apart**
upon maltose binding. The measured shifts are about **6.46 Å with Ru**
and **5.90 Å with Fe**. The model predicts a **6.4% narrower**
distribution. Both experiments show substantial broadening.

The [earlier forecast](mbp_probe.md) used the distance between two
backbone atoms. Here we ask what changes if each label can rotate and
the protein can obstruct different orientations in each structure.
The measurements were already known. This is an exploratory calculation
on maltose-binding protein (MBP).

[AlloMT #47](https://git.uibcdf.org/MolI/allomt/issues/47) ·
[Protocol](validation/mbp_labels_protocol.json) ·
[Distance moments](validation/mbp_labels_moments.json) ·
[Execution receipt](validation/mbp_labels_execution.json)

## What moves?

In the experiment, acridonylalanine (Acd) at residue 322 acts as the
donor. A chelate attached to cysteine at 278 carries the acceptor metal.
[Zagotta et al.](https://doi.org/10.1016/j.bpj.2024.01.033) used custom
label structures, sampled mobile dihedrals and weighted conformations
by repulsive energy in chiLife. They calculated distances from the
centre of the middle acridone ring to the metal, then smoothed the
distribution with a Gaussian of standard deviation 1 Å.
[Methods, pp. 5–6](https://depts.washington.edu/stollgrp/publication/2024_zagotta_et_al/2024_zagotta_et_al.pdf#page=6)

We use a simpler geometric model to isolate steric effects. Its two
links per probe stand for the attachment and remaining reach to the
centre. Both metal complexes share the same proxy. We chose the lengths,
angles and clearance thresholds as assumptions before calculating the
[orientation grid](https://git.uibcdf.org/MolI/allomt/src/commit/586fbf77658c85a88ab636cb132c6a974ba62d12/devguide/validation/mbp_labels_protocol.json).
They are effective dimensions for this sensitivity study. We did not
fit molecular structures or reproduce the chiLife simulations.

| Site | First link from Cβ | Remaining reach | First and second deflections | Minimum centre to atom distance |
| --- | ---: | ---: | ---: | ---: |
| 322, Acd | 1.5 Å | 3.7 Å | 66°, 20° | 3.8 Å |
| 278, chelate | 1.8 Å | 8.0 Å | 66°, 65° | 5.5 Å |

1. Read chain A from [1OMP](https://www.rcsb.org/structure/1OMP)
   for the free structure A and [1ANF](https://www.rcsb.org/structure/1ANF)
   for the bound structure. Keep the 370-residue map and remove the
   two native glutamate side chains beyond Cβ. B omits maltose and C
   keeps its 23 heavy atoms. Exclude waters and crystal neighbours.
   The only difference in retained receptor atom identities concerns
   the two terminal oxygens at Lys370, both over 35 Å from either Cβ
   where observed.
2. Rotate the first link around Cα→Cβ. Zero azimuth points towards
   the projection of Cα→N. Rotate the second around the first, using
   the projected Cα→Cβ as reference. Both deflections are from the
   preceding forward direction. Sample 72 azimuths per link at 5°
   intervals. The indices describe local orientations, so the same
   index follows the residue when its frame moves.
3. Reject a first joint closer than 2.8 Å to a retained heavy atom,
   excluding its own Cα and Cβ. Check the midpoint of the second link
   at 3 Å and the final centre at the site threshold against all
   retained heavy atoms. These three checks approximate steric
   exclusion. They leave internal conformational energies, linker
   chemistry and optical dipole orientation unresolved.
4. Give each surviving orientation equal weight and pair each donor
   centre with every acceptor centre. The Cβ separations of 32.81
   and 35.71 Å exceed the sum of both maximum reaches including
   clearance, 25.8 Å. The probes cannot collide within this construction.
   Compute the population mean and standard deviation of the resulting
   distances. These are proxies for the means of fitted Gaussian
   parameters in the experiment. A heterogeneous distribution need
   not give the same fitted and arithmetic moments.

The [coordinate code](../examples/_mbp_labels.py) calls MolSysMT for
the coordinates, frame vectors and distances. It converts to angstroms
through PyUnitWizard. The [provider guide](ECOSYSTEM.md#mbp-probe-geometry)
describes the data passed between tools.

## Where does the difference arise?

| Population | Donor orientations | Metal orientations | Mean (Å) | SD (Å) |
| --- | ---: | ---: | ---: | ---: |
| Free, A | 1,072 | 845 | 39.19 | 3.06 |
| Bound coordinates, B | 1,269 | 695 | 43.98 | 2.87 |
| Bound with maltose, C | 1,269 | 695 | 43.98 | 2.87 |
| Free, common orientations | 1,072 | 576 | 38.82 | 2.99 |
| Bound, common orientations | 1,072 | 576 | 44.20 | 2.59 |

**Direct occlusion.** Adding maltose at fixed coordinates removed
zero orientations at either end in all ten settings. The closest sugar
atom to Cβ lies at 18.34 Å for 322 and 25.36 Å for 278. Even a fully
extended probe plus its largest required clearance stays within
9.5 and 16.3 Å, respectively. This bound independently explains the
explicit atom checks. It leaves indirect effects of binding on the
protein open.

**Movement of the anchors.** Keeping only the local angle pairs
accessible in both structures gives a mean shift of 5.38 Å and a
bound-to-free width ratio of 0.867. Allowing the two states to populate
different orientations raises the ratio to 0.936. Thus changing the
allowed orientations offsets some of the narrowing. The common set
also changes the free reference, so the two ratios describe different
ensembles.

**Which end contributes?** For distance D, first average over the
metal positions at each donor orientation, then compute the variance
of those averages. Reverse the roles for the metal contribution.
Under independent sampling, the two terms sum to at most the total
variance. The residual describes the non-additive part of the distance.

| Variance (Å²) | Free | Bound | Change |
| --- | ---: | ---: | ---: |
| Donor contribution | 1.282 | 2.007 | +0.725 |
| Metal contribution | 8.092 | 6.200 | −1.892 |
| Total including residual | 9.386 | 8.217 | −1.169 |

The metal term dominates the change **in this model**. The two
measurements alone cannot assign the experimental change to either end.

## How robust is the sign?

Each sensitivity changes one aspect of the primary grid. Both ratio
columns compare C with A. The last column restricts both to the common
orientations. Smoothing the primary distributions by 1 Å changes the
state-specific ratio from 0.936 to 0.942.

| Setting | Mean shift (Å) | Width ratio | Common ratio |
| --- | ---: | ---: | ---: |
| Primary | 4.79 | 0.936 | 0.867 |
| 36 bins per link | 4.89 | 0.934 | 0.860 |
| Half-step offset | 4.89 | 0.927 | 0.866 |
| 144 bins per link | 4.85 | 0.930 | 0.865 |
| Reaches 3.2 and 7 Å | 4.80 | 0.946 | 0.864 |
| Reaches 4.2 and 9 Å | 4.99 | 0.919 | 0.876 |
| Centre clearances 3.3 and 4.5 Å | 4.85 | 0.929 | 0.857 |
| Centre clearances 4.3 and 6.5 Å | 4.65 | 0.928 | 0.880 |
| Second deflections 10° and 50° | 5.58 | 1.025 | 0.931 |
| Second deflections 30° and 80° | 3.98 | 0.914 | 0.866 |

Only the straighter links predict broadening. The sign is sensitive
to a modelling choice. The **failure to reproduce the magnitude**
persists in every setting. These variants share the same two structures
and the same data.

## Can backbone motion make up the difference?

The same crosses used for the [width readings](mbp_probe.md#what-did-the-two-measurements-show)
also give the mean distances. We calibrated the horizontal axes at
40 and 45 Å and checked the other six ticks within one pixel. The
reading sensitivity of ±0.10 Å per mean gives ±0.20 Å on each shift.
It describes graphical precision only.

| Experiment at 0 and 3 mM maltose | Free mean (Å) | Bound mean (Å) | Shift (Å) | Width ratio and reading range |
| --- | ---: | ---: | ---: | ---: |
| [Ru, panel 2C](https://depts.washington.edu/stollgrp/publication/2024_zagotta_et_al/2024_zagotta_et_al.pdf#page=20) | 40.11 | 46.57 | 6.46 | 1.923 (1.800–2.057) |
| [Fe, panel 4D](https://depts.washington.edu/stollgrp/publication/2024_zagotta_et_al/2024_zagotta_et_al.pdf#page=22) | 40.70 | 46.60 | 5.90 | 1.793 (1.708–1.884) |

Let p be the geometric width ratio and b the projected Cα width
ratio from the [committed predictions](validation/mbp_probe_forecast.json).
Assume independent contributions to the observed distance with a fixed
backbone scale. If the backbone accounts for fraction f of the free
variance, the combined width ratio is

```text
R(f) = sqrt((1 − f) p² + f b²),    0 ≤ f ≤ 1
```

This combines dimensionless ratios. Adding an elastic network variance
directly to an Å² variance would require a physical calibration.
The full range runs from the smaller ratio to the larger. At f = 0.5
with the primary geometry, B gives 0.994 and 1.042, reinforced contacts
I give 0.989 and 1.037, and the explicit sugar C gives 0.990 and
1.040 at the 12 and 14 Å cutoffs.

Across the ten settings and both cutoffs, the upper bound is **1.138**.
The lowest graphical value is **1.708**. Even allowing the earlier
error factor of 1.10 gives no overlap. Adding equal smoothing to both
states can only draw the probe ratio closer to one. The calculation
does not bound a model with correlated probe and protein motion,
state-dependent weights within the allowed region or a different
mapping from distances to fitted widths.

## What to test next

The [follow-up](mbp_covariance.md) compares a published Ru distance
distribution with both measured centres and widths. The corresponding
distribution for Fe remains open.
A more flexible future model will need a criterion fixed before seeing
a new result. Reserve [SthK](https://elifesciences.org/articles/106892)
as a candidate for an independent protein test under
[#41](https://git.uibcdf.org/MolI/allomt/issues/41). No SthK measurements
enter this study. Check construct identity, ligand conditions, available
structures, label clearance and endpoint compatibility with results
masked before choosing any reporter.

## Reproduce the comparison

The [replay](../examples/replay_mbp_labels.py) uses the standard library
and pinned inputs in Git. It checks the previous forecast and readings.
The [tests](../tests/test_mbp_labels.py) cover the angular controls,
variance decomposition, axis calibration and attainable ratios.

```bash
work=$(mktemp -d)
python -B -S examples/replay_mbp_labels.py "$work/result.json"
```

With the [shared inputs](shared_development_data.md) and the providers
in the receipt, repeat the steric checks and read both axes of the two
plots from the original PDF. The earlier mechanical predictions remain
fixed. The [separate forecast check](mbp_probe.md#reproduce-the-comparison)
rebuilds those projections.

```bash
root=/fast_data_2/MolI/allomt/local_data
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
    python -B examples/replay_mbp_labels.py "$work/checked.json" \
    --structures "$root/structures" --paper "$root/references/mbp_probe/zagotta2024.pdf"
cmp "$work/result.json" "$work/checked.json"
```
