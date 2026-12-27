# How much would probe and backbone motion have to correlate?

**A constant correlation cannot explain both measured widths.**
For the ruthenium probe, combining the published label distributions
with the mobile maltose model requires a correlation of magnitude
**0.62 or greater** in at least one state. Even the most favourable
combination of readings, smoothing choices and backbone models tested
for these curves requires about **0.54**.

Within this model the correlation must increase on binding. It can
remain negative in both states. Neither study measured a probe–backbone
correlation. These are constraints on one proposed explanation.

[AlloMT #48](https://git.uibcdf.org/MolI/allomt/issues/48) ·
[Protocol](validation/mbp_covariance_protocol.json) ·
[Figure readings](validation/mbp_covariance_readings.json) ·
[Execution record](validation/mbp_covariance_execution.json)

## Which measurements belong together?

We reuse the [width measurements](mbp_probe.md#what-did-the-two-measurements-show)
at 0 and 3 mM maltose for Acd322 and a cysteine-linked chelate at
278 in maltose-binding protein (MBP).
[Zagotta et al.](https://doi.org/10.1016/j.bpj.2024.01.033) fitted
distance distributions using time-resolved transfer. Each experimental
width below is the plotted average of fitted standard deviations.

[Gordon et al.](https://doi.org/10.1016/j.bpj.2024.01.034) modelled
custom labels with chiLife on 1OMP and 1ANF. Their
[Figure 1C](https://depts.washington.edu/stollgrp/publication/2024_gordon_et_al/2024_gordon_et_al.pdf#page=19)
has two gold traces for the ruthenium complex on our pair. The black
traces represent a different iron complex on 295–211. The purple
traces use dabcylM. Neither supplies the distribution of the
three-phenanthroline iron complex at 278.

| Ru at 278 | Resting mean (Å) | Active mean (Å) | Resting width (Å) | Active width (Å) | Width ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| Time-resolved experiment | 40.11 | 46.57 | 2.28 | 4.38 | 1.923 |
| Published simulation, as plotted | 39.59 | 45.55 | 2.90 | 2.67 | 0.919 |
| Simulation after removing smoothing variance | 39.59 | 45.55 | 2.73 | 2.47 | 0.907 |
| [Earlier two-link proxy](mbp_labels.md) | 39.19 | 43.98 | 3.06 | 2.87 | 0.936 |

The predicted mean shift from the published traces is 5.96 Å,
closer to the measured 6.46 Å than the earlier 4.79 Å. The
distributions still narrow instead of broadening. The simulations
were smoothed by a Gaussian of SD 1 Å. For an independent convolution
the variances add, so the second calculation subtracts 1 Å² before
taking each square root. Both choices are approximate. We recovered
moments from the plotted curves, without access to individual rotamers
or the fluorescence decays. We did not run chiLife.

### Check the traces using the published transfer efficiencies

The [panel reader](../examples/_mbp_covariance_panels.py) checks the
author-hosted pre-proof by hash. It groups adjacent gold pixels, reads
88 columns of the solid trace and 45 centres of isolated dashes,
and bridges the intersection and missing portions by linear
interpolation. The integrals before normalisation are 1.0012 and
1.0047. The [protocol](validation/mbp_covariance_protocol.json)
specifies the regions, tails and colour thresholds. We moved the
interior points vertically by two pixels or horizontally by one
pixel towards or away from the peak in four separate checks.

For a distribution P(r), the static transfer efficiency is the
average of `1 / (1 + (r / R₀)⁶)` under P. The replay integrates the
interpolated curves using Simpson panels of at most 0.2 Å. We checked
against the horizontal positions in
[Figure 8A](https://depts.washington.edu/stollgrp/publication/2024_gordon_et_al/2024_gordon_et_al.pdf#page=26).
The vertical positions give measured steady-state efficiencies.
We assign the point with higher measured efficiency to the resting
state for both colours, using the decrease in quenching upon maltose
addition in [Figure 5](https://depts.washington.edu/stollgrp/publication/2024_gordon_et_al/2024_gordon_et_al.pdf#page=23).
These steady-state data have a different measurement protocol from
the time-resolved widths.

| Chelate and R₀ | State | Predicted E from 8A | Integrated E from 1C | Measured E from 8A |
| --- | --- | ---: | ---: | ---: |
| [Ru(bpy)₂phenM]²⁺, 43.5 Å | Resting | 0.6345 | 0.6349 | 0.6471 |
| [Ru(bpy)₂phenM]²⁺, 43.5 Å | Active | 0.4360 | 0.4356 | 0.4807 |
| [Fe(phenM)₃]²⁺, 41.8 Å | Resting | 0.5805 | Unavailable | 0.5656 |
| [Fe(phenM)₃]²⁺, 41.8 Å | Active | 0.3798 | Unavailable | 0.4219 |

For Ru the absolute differences between the two calculated efficiencies
stay below 0.0005 through all four perturbations. This checks agreement
between two figures in the same paper. The observed efficiencies are
separate data. The calculated discrepancies are smaller than the
variation of about 0.001 from using the coloured area centroid in
place of the centre of the bounding box.

### Why the iron result is incomplete

At R₀ = 41.8 Å, a single distance of 39.5975 Å produces E ≈ 0.5805.
A mixture at 35.5975 and 43.5975 Å with near probability 0.49988
gives the same efficiency. The first distribution has zero width,
the second about 4 Å. The [replay](../examples/replay_mbp_covariance.py)
constructs both alternatives for every point. They demonstrate the
ambiguity of a single efficiency. The Fe width measurements are
available, but the chemistry-specific Fe model entry remains empty.

## Can the same correlation explain both states?

Treat the measured width as the standard deviation of two additive
scalar contributions along the reporter distance. Use the **absolute**
probe widths p and q from a static-backbone model. Let t be the
unknown resting backbone SD in Å. Let b give the ratio of bound to
free backbone SD from the [fixed forecast](validation/mbp_probe_forecast.json).
The model for the two observed widths u and v is

```text
u² = p² + t²     + 2 ρ₀ p t
v² = q² + (bt)²  + 2 ρ₁ q b t
```

This assumes a transferable conversion from fluctuations to distance
within a comparison. Each model and cutoff may have its own t. Other
measurement noise and state-specific calibration factors could change
the result.

If ρ₀ = ρ₁, divide the second width by b. Both widths then equal the
length of the same unknown vector added to a probe vector along one
axis. The tips of the probe vectors are separated by d = |p − q/b|.
A triangle with sides u, v/b and d must exist. Conversely any such
triangle gives a common correlation by placing the two probe tips
on the same axis. Thus the exact criterion is

```text
|u − v/b| ≤ |p − q/b| ≤ u + v/b .
```

For the explicit 14 Å network and the plotted Ru curves the two
sides differ by 1.586 Å, but the probe tips are only 0.551 Å apart.
Allowing both experimental widths to move by 0.10 Å still leaves
a gap of 0.847 Å. The test fails in all 60 comparisons using the
Ru traces and all 120 using the earlier shared geometric model.
These comparisons reuse the measurements and do not constitute
independent replicates.

The violation has the same direction throughout. Even at the nearest
ends of the reading intervals, v/b exceeds u + d. Holding ρ₀ fixed
would cap v/b at u + d. Reducing the second correlation would decrease
that width further. **Every feasible solution therefore has ρ₁ > ρ₀.**

## How large must a varying correlation be?

For a candidate bound h on both absolute correlations, one state's
width squared must lie between `p² + t² − 2hpt` and
`p² + t² + 2hpt`. Intersect this range with the squared experimental
interval. Solving the quadratic inequalities gives an interval of
allowed t values. Repeat with q/b and v/b. The two intervals must
overlap. Increasing h can only enlarge the feasible set, so a
bisection finds the smallest h. The report retains one compatible
choice of t and correlations for each case. If h = 1 is insufficient,
it records no solution.

| Ru label input | Mobile maltose cutoff | Minimum h at plotted widths | Minimum h allowing reading error |
| --- | ---: | ---: | ---: |
| As plotted | 12 Å | 0.627 | 0.586 |
| As plotted | 14 Å | 0.621 | 0.578 |
| Smoothing variance removed | 12 Å | 0.603 | 0.561 |
| Smoothing variance removed | 14 Å | 0.586 | 0.542 |

Across the three mechanical models B, I and C, two cutoffs, five
trace readings and two smoothing treatments, the lowest h allowing
experimental reading error is 0.539. The analogous minima across
the ten two-link geometries are 0.496 for Ru and 0.426 for Fe.
Those last two numbers use the shared proxy. The reading intervals
measure digitisation sensitivity only.

The resting measurement alone explains much of the constraint. Its
width u is smaller than the published Ru probe SD p throughout the
tested readings. Thus ρ₀ must be negative. Completing the square
gives `u² = (t + pρ₀)² + p²(1 − ρ₀²)`. For the central resting
widths the upper limit on ρ₀ is about −0.620 with smoothing and
−0.549 without it.

**A change of sign is optional.** In the as-plotted 14 Å case,
t = 1.935 Å with correlations −0.621 and +0.621 minimises the larger
magnitude. With t = 3.5 Å, correlations −0.762 and −0.173 also
reproduce both central widths. This ambiguity persists even if the
widths are read perfectly.

## What would discriminate the explanations?

Estimate the two contributions from matched observations or a joint
ensemble of probe centres and backbone distances. Check the inferred
covariance in each state and propagate the same distances through
the time-resolved measurement model. Independent static label samples
cannot estimate their covariance with backbone motion. A fixed-angle
or fitted Gaussian approximation can also change the inferred width.
Retain the iron case for a matched density or rotamer source.
The [SthK follow-up](sthk.md) excludes the proposed pair on structural
grounds. Independent testing remains open under
[#41](https://git.uibcdf.org/MolI/allomt/issues/41).

## Reproduction

The [replay](../examples/replay_mbp_covariance.py) and its optional
figure checks need only the Python standard library. Both output files
must be new. The second invocation needs the [shared PDFs](shared_development_data.md).

```bash
work=$(mktemp -d)
python -B -S examples/replay_mbp_covariance.py "$work/report.json"
root=/fast_data_2/MolI/allomt/local_data/references/mbp_probe
python -B -S examples/replay_mbp_covariance.py "$work/checked.json" \
    --paper "$root/gordon2024.pdf" --measurements "$root/zagotta2024.pdf"
cmp "$work/report.json" "$work/checked.json"
```

The [regression tests](../tests/test_mbp_covariance.py) reconstruct both
experimental widths from every feasible solution. They also check cases
with a common correlation, a solution only at unit magnitude, no solution,
and zero backbone variance.
