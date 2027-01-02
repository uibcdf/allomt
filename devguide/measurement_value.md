# Second-readout value and bounded assembly activity

This round follows [R21](paired_evidence.md). Study choices and the ten
commissioned milestones are registered before the new outcome comparisons.
[Owning issue and protocol](https://git.uibcdf.org/MolI/allomt/issues/99)

| Milestone | Delivered evidence |
| --- | --- |
| 1. Minimum information for a second readout | The two-step planner accepts a strict conditional information threshold in bits and can stop after observing the first readout. |
| 2. Dependence scenarios | `blend_joint_measurement_likelihoods` mixes a fitted joint table and its product-marginal control while preserving both marginal distributions. |
| 3. R21 development replay | The 22 reserved dates reproduce the decline from adding a second readout to the same first measurement at the zero threshold. |
| 4. New held-out construct panel | F164T and Q294V have three complete common calibration dates in 2018 and three reserved dates in 2019. |
| 5. Compare loss by physical date | `assess_paired_block_loss_gain` weights paired test blocks equally and retains their percentile bootstrap interval. |
| 6. Nuclear threshold sensitivity | `assess_chesca_nuclear_thresholds` repeats clustering on fixed measured matrices and reports the intersection across all declared cuts. |
| 7. PKA threshold replay | Three PKA-C and five PKA-JC pairs survive the 0.90, 0.95 and 0.98 cuts in both nuclei. |
| 8. Bounded absolute assembly activity | `fit_bounded_two_state_activities` tests for a common activity pair using bounded fractions and absolute observations. |
| 9. Provider receiving | The same LandscapeMT revision and TopoMT profiling issue retain their known gates. |
| 10. Reproduction, credit and validation | Three executed cases, focused checks, isolated method credit and reproducible evidence. |

## Prioritize a second observation

The existing two-step planner computes conditional expected information in bits.
A second measurement must fit the original budget and strictly exceed the
declared minimum information. A first readout may also change when the
threshold changes. The default minimum of zero preserves the previous
positive-information rule. The new threshold is a planning criterion on
expected information rather than a conversion from experimental effort.
The executed planning credit remains Lindley's expected information.
[Information criterion](https://doi.org/10.1214/aoms/1177728069)

Given a calibrated pair table J and the product I of its own marginals,
evaluate w·J + (1−w)·I at weights 0, 0.5 and 1. All tables have the same
marginals for a single readout. This finite sensitivity grid assumes no
prior distribution on the scenario weights and does not estimate a blend
from reserved observations. Keep the same per-cell smoothing mass and assay
rules used in R21.

## LacI comparisons with date-level pairing

Use the pinned transcriptional dataset at operator O2 and 260 repressors.
Apply the ±0.02 category band to same-date fold changes at 5, 25 and 1000 µM
relative to 0 µM. Both panels use nine total pseudocounts per 3×3 table and
equal construct priors. The R21 development panel retains the original
WT/Q21A/Y20I date split. The second panel uses the F164T and Q294V labels from
the published table. It trains on their three complete paired dates in
April 2018 and reserves three new paired dates in March 2019. Each new
verification date includes both constructs. The dataset and publication are
shared, so the second panel tests a different construct/date slice.
[Original assay](https://doi.org/10.1073/pnas.1907869116) ·
[Dataset](https://doi.org/10.5281/zenodo.2721798)

Score the realized construct with negative log probability in bits. Within a
date, average the row losses before comparing models. Each physical date has
one vote. Positive gain denotes lower loss after using the plan. The primary
comparator uses only that plan's first readout. A supplementary comparator
uses the best single readout selected by expected information from calibration
alone. This comparator was added after inspecting the first choices in the
replay, because some gates switch the first readout to a weaker dose. It
reuses the same held-out outcomes without tuning a scenario parameter.
[Log score](https://doi.org/10.1111/j.2517-6161.1952.tb00104.x)

| Panel | Joint weight | Minimum second gain, bits | Second reads | Mean gain over same first | Mean gain over best single |
| --- | ---: | ---: | ---: | ---: | ---: |
| R21 replay | 0 | 0 | 27 | −0.0344 | +0.0694 |
| R21 replay | 0.5 | 0 | 27 | −0.0649 | +0.0389 |
| R21 replay | 1 | 0 | 27 | −0.1116 | −0.0078 |
| R21 replay | 0 or 0.5 | 0.05 | 0 | 0 | 0 |
| R21 replay | 1 | 0.05 | 27 | −0.1116 | −0.0078 |
| F164T/Q294V | 0 | 0 | 6 | +0.0700 | +0.0700 |
| F164T/Q294V | 0.5 | 0 | 6 | +0.0934 | +0.0934 |
| F164T/Q294V | 1 | 0 | 4 | +0.1383 | +0.1383 |
| F164T/Q294V | 0 | 0.05 | 0 | 0 | 0 |
| F164T/Q294V | 0.5 | 0.05 | 6 | +0.2691 | +0.0741 |
| F164T/Q294V | 1 | 0.05 | 6 | +0.3333 | +0.1383 |

For the new panel, the best single readout is 5 µM. At 0.05 bits, weights
0.5 and 1 choose 1000 µM first. Much of their apparent gain against that
first readout disappears against the best single baseline. In the R21
replay, all three zero-threshold scenarios worsen loss relative to their
own first readout. Their 95% paired date-bootstrap intervals include zero.
At weight 1 the full model also falls short of the best single readout.
The second panel has three verification dates. Its exact 27 ordered
bootstrap resamples describe variability conditional on the fitted models.
The small sample limits inference about repeatability across laboratories
or constructs. No scenario is selected using the reserved results.
[Bootstrap](https://doi.org/10.1214/aos/1176344552)

## PKA sensitivity across the cutoff grid

Re-cut the fixed proton, nitrogen and combined-shift correlation matrices on
R20's provisional shared assignment axis. Use the same complete-linkage tie
rule and keep unresolved channels distinct from non-membership. Persistent
pairs co-cluster in both H and N at every declared cutoff. Combined-only
comparisons use pairs measurable in all three channels. The data and
perturbation conditions are unchanged between cuts.
[Original CHESCA-I stage](https://doi.org/10.1038/srep07306) ·
[PKA dataset](https://doi.org/10.13020/7DB9-VD97)

| Construct | H/N pairs at 0.90 | At 0.95 | At 0.98 | Present at all three |
| --- | ---: | ---: | ---: | ---: |
| PKA-C | 25 | 14 | 3 | 3 |
| PKA-JC | 15 | 12 | 5 | 5 |

Separate-channel agreement under these thresholds is a sensitivity check
within the measured panel. Distinct spectral anchors, provisional assignment
coverage and independent functional corroboration remain open.

## Fit common absolute assembly activities

Each exposure provides a matched two-state composition and an interval for
the absolute activity on the same normalization basis. With activities
(a_1,a_2) and normalized state-2 fraction (p), the modeled activity is
((1-p)a_1+pa_2). Intersect both reported fraction bounds with normalization
before allowing the exposure-specific fraction to vary. Split by activity
ordering so the minimum and maximum predicted mixture are linear in the two
activities. Their overlap with the observation gives two linear inequalities.
The bounded two-variable calculation enumerates feasible vertices using
exact rational arithmetic internally, including point and line regions.

A constructed example spans monomer activities [1.875, 3.75] s⁻¹ and dimer
activities [6.25, 8.125] s⁻¹. Those coordinate projections share a joint region
and are not independent intervals. In another comparison, disjoint observed
activities at the same exact composition eliminate every common pair.
Normalization can establish that the compositions are identical even when
the second fraction alone is reported broadly. Missing absolute measurements
give a partial feasible region, with status incomplete. The demonstration
assumes independent admissible fractions across exposures and invariant
state activities. Matched measured PKM2 activity and assembly observations
remain an empirical gate.

## Provider status

The bounded synchronization check found the same LandscapeMT remote
`3a2d0341dc41` and the same TopoMT remote `50e72606824e`. The recorded
LandscapeMT source import fails before basin receiving. Neither the
inspected release response nor either owning issue supplied new evidence
that changes the previous decision. Reuse the R21 failure and R18 profile
receipts until the owner supplies a relevant change. Concurrent provider work
was preserved.
[LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7) ·
[TopoMT #206](https://git.uibcdf.org/MolI/topomt/issues/206)

[Execution receipt](validation/measurement_value/README.md)
