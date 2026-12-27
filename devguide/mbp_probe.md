# Can explicit maltose predict how much a new reporter broadens?

**The forecast got the direction right and missed the magnitude.**
For a new probe pair in maltose-binding protein (MBP), the model
predicted width ratios of **1.042 and 1.134** at two network cutoffs.
The two measured ratios read from the plots were about **1.92 and 1.79**.
The simpler model using bound receptor coordinates alone came closer at
both cutoffs. No prediction met the error limit.

[AlloMT #46](https://git.uibcdf.org/MolI/allomt/issues/46) ·
[Protocol](validation/mbp_probe_protocol.json) ·
[Mechanical inputs](validation/mbp_probe_mechanics.json) ·
[Committed forecast](validation/mbp_probe_forecast.json) ·
[Figure readings](validation/mbp_probe_readings.json) ·
[Execution receipt](validation/mbp_probe_execution.json)

## What was held out?

The [earlier calibration](mbp_maltose.md) used different acceptor
positions. Here the donor is acridonylalanine (Acd) at 322 and a
cysteine at 278 carries a ruthenium or iron chelate. The two series
test the same structural prediction. They reuse the protein, ligand,
laboratory and donor position. This retrospective comparison tests
transfer across probe measurements. Generalisation to another protein
remains open.

1. We inspected the probe identities, figure captions, sample counts
   and structural clearance with the outcomes masked. We fixed the
   [selection and decision rule](https://git.uibcdf.org/MolI/allomt/src/commit/d8f0a17ddcb5a9ee8987c21764047c4279bcfa7e/devguide/validation/mbp_probe_protocol.json).
2. We computed and pushed the [numeric forecast](https://git.uibcdf.org/MolI/allomt/src/commit/06c3acb0c63a8efb4d10aa345ed22b7ec76d68cd/devguide/validation/mbp_probe_forecast.json)
   before inspecting either plot. That revision runs without any
   experimental reading file.
3. We then read the plots. The [scorer](../examples/score_mbp_probe.py)
   verifies the original forecast and the separate reading file by hash.

## What was predicted?

The endpoint is the ratio of average fitted Gaussian widths at 3 mM
and 0 mM maltose. A width is the standard deviation of a fitted distance
distribution. Averaging those widths differs from pooling all distances
or computing the standard deviation across experiments.

Use [1OMP](https://www.rcsb.org/structure/1OMP) for the free receptor A
and [1ANF](https://www.rcsb.org/structure/1ANF) for the bound geometry B.
I reinforces existing contacts within the sugar footprint with the total
cross-edge weight. C adds all 23 mobile maltose heavy atoms to B. The
[measurement code](../examples/_mbp_probe.py) reuses the original 370 Cα
map, MolSysMT distances, BindingMT contacts and ElastNetMT projections.
The networks contain the native residues at the probe positions and omit
the tags and labels.

The Cα atoms at 322 and 278 are 17.45 and 24.17 Å from the closest
sugar atom. Neither position has a direct 4.5 Å heavy-atom contact
or a network edge to the ligand. At 211 the Cα is 11.56 Å away.
We excluded the 295–211 pair from remote scoring at both cutoffs.
We matched ten disjoint control pairs from 5,750 eligible ordered
pairs on their separation and the two clearances in B.

Let V be the variance projected along the Cα separation. Assume that
the measured distance depends linearly on that separation with
additional independent probe noise of constant variance. If f is the
fraction of free reporter variance due to the backbone, the predicted
width ratio for model X is

```text
R_X = sqrt((1 − f) + f V_X / V_A)
```

The primary forecast uses f = 1. Smaller fractions bring all predictions
closer to one. We fixed f = 0.5 and 0.25 as sensitivities. This mapping
uses the same coefficients for both chelates. It cannot model
state-specific label interactions or changes in probe orientation.

| Network cutoff | B ratio | I ratio | C ratio | C decrease in variance from B | Matched median decrease |
| --- | ---: | ---: | ---: | ---: | ---: |
| 12 Å | 1.0484 | 1.0390 | 1.0415 | 1.301% | 1.426% |
| 14 Å | 1.1377 | 1.1287 | 1.1339 | 0.678% | 0.750% |

A and B differ in geometry. The predicted broadening comes from that
change. Adding the sugar to B reduces the projected variance slightly,
by less than the matched median. This distinction matters when attributing
a correct direction to the explicit ligand.

## Could the proposed improvement be observed?

We set an absolute log error limit of log(1.10) and required a reduction
in that error of at least log(1.02) against each of B, I and unchanged
width. These are working thresholds, chosen before mechanical scoring.
We also required the fixed-geometry variance decrease to exceed the
matched median. The rule applies at both cutoffs with both chelates
throughout the graphical reading range.

For a forecast p, baseline b and observation y on the log scale,
the gain is |b − y| − |p − y|. The triangle inequality bounds it by
|p − b|. Equality holds for every baseline at y = p. The smallest
distance to a baseline therefore gives the **largest simultaneous gain**
for a single forecast. At 12 Å the closest baseline was I. At 14 Å
it was B. The maximum gain factors were **1.00246** and **1.00341**.
Neither reaches 1.02, even at a perfectly predicted observation.
This conclusion was available before reading the plots.

## What did the two measurements show?

[Zagotta et al. (2024)](https://doi.org/10.1016/j.bpj.2024.01.033)
show the averages as black crosses over the two groups. We used
[Figure 2C](https://depts.washington.edu/stollgrp/publication/2024_zagotta_et_al/2024_zagotta_et_al.pdf#page=20)
and [Figure 4D](https://depts.washington.edu/stollgrp/publication/2024_zagotta_et_al/2024_zagotta_et_al.pdf#page=22)
in the author-hosted journal pre-proof. The numbers below are approximate
readings of the vertical coordinates. The black points are the 0 mM
group and the red points are the 3 mM group.

| Chelate | Reported n at 0 / 3 mM | Free width (Å) | Bound width (Å) | Ratio | Reading sensitivity |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Ru(bpy)₂phenM]²⁺ | 14 / 14 | 2.28 | 4.38 | 1.923 | 1.800–2.057 |
| [Fe(phenM)₃]²⁺ | 16 / 13 | 3.19 | 5.71 | 1.793 | 1.708–1.884 |

The [source check](../examples/_mbp_probe_panels.py) reads the original
pixel rows of the six labelled ticks and the horizontal strokes of the
mean markers. The outer ticks calibrate the scale. The other four verify
it within one pixel. The sensitivity calculation varies each average
independently by the larger of four pixels and 0.10 Å. In both panels
0.10 Å dominates. This interval measures sensitivity to digitisation.
We did not infer sampling errors, sample pairing or confidence levels.

| Chelate | Cutoff | Absolute log error for C | Gain over B | Gain over I |
| --- | ---: | ---: | ---: | ---: |
| Ru | 12 Å | 0.6130 | −0.00655 | +0.00246 |
| Ru | 14 Å | 0.5281 | −0.00340 | +0.00454 |
| Fe | 12 Å | 0.5434 | −0.00655 | +0.00246 |
| Fe | 14 Å | 0.4585 | −0.00340 | +0.00454 |

All measured ratios exceed all predictions throughout the reading range.
Consequently the gains depend only on the distance between predictions
and have the same values for both acceptors. The negative result also
holds with half or double interface weight, carbon-only maltose or
the smaller backbone fractions. These checks share the same data.

### Why stronger springs cannot recover the missing broadening

This is a follow-up interpretation. Keep the receptor coordinates
and springs fixed. For a given receptor displacement, minimising the
added nonnegative spring energy over all mobile ligand displacements
can only leave the receptor energy unchanged or increase it. Thus
the compliance for a balanced force pair along the reporter, and
hence its projected variance, cannot exceed B. This argument assumes
a stable network with only the six rigid motions removed.

For either cutoff and any f between zero and one the predicted ratio
is at most 1.138. Even the smallest graphical estimate, 1.708, is
over 1.50 times that upper limit. Changing the cross-edge weight alone
cannot recover the measured magnitude. The data do not identify which
assumption fails. The [subsequent comparison](mbp_labels.md) allows
state-dependent label positions. It uses these data for development
and reserves another protein for testing.

## Reproduce the comparison

Both steps work with only the Python standard library and the files
in Git. Use a new path for each output.

```bash
work=$(mktemp -d)
python -B -S examples/forecast_mbp_probe.py "$work/forecast.json"
python -B -S examples/score_mbp_probe.py "$work/result.json" --forecast "$work/forecast.json"
```

With the providers in the receipt and the [shared inputs](shared_development_data.md)
you can also repeat the measurements on the two PDB files and check
the original figure positions.

```bash
root=/fast_data_2/MolI/allomt/local_data
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
    python -B examples/forecast_mbp_probe.py "$work/rebuilt.json" --structures "$root/structures"
python -B -S examples/score_mbp_probe.py "$work/checked.json" \
    --forecast "$work/rebuilt.json" --paper "$root/references/mbp_probe/zagotta2024.pdf"
cmp "$work/result.json" "$work/checked.json"
```

The [forecast tests](../tests/test_mbp_probe_forecast.py) cover the
mapping, controls and gain bound. The [scoring tests](../tests/test_mbp_probe_score.py)
include a successful synthetic case, an advantage lost under uncertainty,
an ambiguous reading, incorrect conditions and a changed forecast.
