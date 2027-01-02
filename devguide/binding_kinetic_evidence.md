# Separate binding rates, equilibrium affinity and readout time

[AlloMT #103](https://git.uibcdf.org/MolI/allomt/issues/103) follows
the [cooperativity and energetics cases](cooperativity_energetics.md).
It compares supplied rates for an explicitly declared elementary
binding step, tests where that model cannot be qualified and uses the
results to choose a time-resolved measurement.

## Ten milestones and evidence

| Milestone | Executed evidence |
| --- | --- |
| 1. Receive elementary binding kinetics | `assess_binding_rates` uses explicit units and yields kinetic Kd, residence time and washout half-time where supported. |
| 2. Decompose affinity changes | `compare_binding_rates` returns both rate log-ratios and their difference with enclosing bounds. A rate-scaling control retains the same affinity. |
| 3. Check equilibrium independently | The matched comparator preserves the basis of its Kd. A constructed independent discrepancy is flagged and the fit-derived PDZ3 values remain algebraic checks. |
| 4. Predict a finite binding readout | `predict_binding_fraction` handles constant free ligand, shared starts and ideal washout. A supplied off-rate supports washout even when affinity remains unresolved. |
| 5. Decompose kinetic double-mutant cycles | `assess_kinetic_mutant_cycle` retains distinct arms, accepts one complete ligand mutation axis and keeps partial rates visible. |
| 6. Replay isolated PDZ3 cycles | All 63 complete cycles reproduce. Association and dissociation contributions oppose at the points of 22 cycles. |
| 7. Test apparent phase assignments | Two assignments of the measured PSG phases give different apparent Kd ranges. A pulse-tail control shows why a single rate loses information. |
| 8. Challenge a dissociation-only rule | The M2 study reports one positive, four neutral and fourteen negative equilibrium classifications within the 19 slower-off candidates. |
| 9. Select a diagnostic delay | Equal-affinity analytical models supply explicit Bernoulli likelihoods. The plan selects a 5 s washout readout on the declared grid. |
| 10. Deliver reproducible cases | Both examples run from the pinned inputs with standalone and credited results, retained receipts and a current provider checkpoint. |

## Interpret the rates for one elementary step

Create a `BindingRateObservation` with the same binding context and
ligand for paired comparisons. Supply `k_on` in `L/(mol*s)` and
`k_off` in `1/s`. For a single exponential in the absence of
rebinding, the residence time is `1/k_off` and the half-time is
`ln(2)/k_off`. The equilibrium relationship is
`Kd = k_off/k_on`. Bounds describe the supplied parameter rectangle.
Leave unknown rates or bounds unspecified.

The treated-minus-reference affinity log-ratio is
`ln(k_off,t/k_off,r) − ln(k_on,t/k_on,r)`. Both rates can slow
together with negligible equilibrium change. Supply an independently
measured, matching equilibrium Kd when available. Kd calculated from
the same rates gives an arithmetic check with basis `rate_derived`.
The operation retains whether the point residual was within a caller
tolerance. This describes consistency of the supplied observables.
[Rapid mixing and rate relationships](https://doi.org/10.1385/1-59259-912-5:323)

For a fixed free ligand concentration, multiply the on-rate by that
concentration and reuse the [two-state relaxation calculation](two_state_exchange.md).
Use zero free ligand for ideal washout. A changing free concentration,
multiple kinetic phases and unidentified binding states require a
different model.

## Compare PDZ3–CRIPT kinetic cycles

Read the same pinned S1B sheet as the [structural comparison](pdz3_cript_coupling.md).
Here the question is the kinetic decomposition, so use all available
substitutions, including direct contacts. Fit-derived Kd values in
98 unique worksheet rows agree with `k_off/k_on`. One double-mutant
row lacks measurements. Retain the exact row numbers and arm identities.
The ligand variants match their respective peptide axis of the cycle.

For rate `k`, compute `ln(k_double × k_WT / (k_A × k_B))`.
The Kd cycle is the off-cycle minus the on-cycle. Multiply by the
workbook thermal factor with a minus sign to reproduce the authors'
coupling convention. Compare a sensitivity box with the margin
`ln(1.25)`, using the printed error on each available rate. Reused
arms and correlated errors preclude treating the cycle counts as
independent uncertainty estimates.

| CRIPT perturbation | Complete cycles | Point on/off contributions oppose | Opposition resolves both rate boxes beyond the margin | Small affinity cycle and larger point rate term |
| --- | ---: | ---: | ---: | ---: |
| P−3 | 32 | 12 | 0 | 1 |
| P−2 | 31 | 10 | 0 | 1 |

In the last column, the absolute Kd log-cycle lies inside the margin
and at least one rate log-cycle exceeds it. The results illustrate why
one equilibrium statistic misses dynamical detail. The observed Kd
column is derived from the fitted rates, so it supplies no independent
test of the single-step kinetic model.
[Primary experiment and Dataset S1B](https://doi.org/10.1073/pnas.2007201117) ·
[Four-arm nonadditivity](https://doi.org/10.1371/journal.pcbi.1004771)

## Compare two limits on kinetic interpretation

**PSG and CRIPT.** Separate apparent association and displacement
phases from the [published stopped-flow experiment](https://doi.org/10.1074/jbc.RA119.011050).
Pair fast with fast and slow with slow to obtain apparent ratios of
0.233 and 0.304 µM. Cross the assignments and they become 0.029 and
2.411 µM. The authors report calorimetry around 0.2 µM at 20–30 °C
with kinetics at 10 °C. That comparison is contextual evidence about
the pairing. The temperatures preclude qualifying it as matched
equilibrium closure.

The two measured displacement rates and signal amplitudes give a
normalized calculated signal of 0.287 at 5 seconds. A single
exponential with the same initial slope gives 0.061. These are
calculations with the reported point parameters. The fractional
amplitudes weight the signal and carry no direct assignment of state
populations. This case uses neither raw trace fitting nor a fitted
multistate generator.

**Human M2 and NMS.** The [M2 experiment](https://doi.org/10.1073/pnas.1612353113)
selected 19 of 38 investigated compounds by the apparent NMS
dissociation screen at 100 µM modulator. The 19 reported equilibrium
classifications contain 14 negative, four neutral and one positive
cooperativity, using the authors' grouping. A rule predicting stronger
equilibrium affinity for every selected slower-off compound would
agree with only 1 of 19. This reconstructs agreement from published
aggregate counts within the selected subset. There is no matching
on-rate table supplied to this replay and no new affinity calculation
for those compounds.

## Choose a time-resolved measurement

The constructed fast and slow hypotheses have the same Kd of 1 µM
and a tenfold difference in both rates. Each candidate measurement is
one binary bound/unbound observation with equal cost. At equilibrium
and free ligand of 1 µM both models give p(bound) = 0.5. An initial
bound fraction of one and ideal washout give distinct probabilities.
Use them as explicit likelihoods in the
[experiment planner](predictive_planning.md#discriminating-the-next-measurement).

| Candidate | Expected information (bits) |
| --- | ---: |
| Equilibrium | 0 |
| Washout at 0.5 s | 0.138 |
| Washout at 2 s | 0.371 |
| Washout at 5 s | 0.377 |
| Washout at 10 s | 0.214 |

The 5 s reading leads on the tested grid. Its small advantage over
2 s is conditional on the specified model, equal priors and readout
costs. Exposure, instrument dead time and a calibrated observation
error model would be needed for a real choice.

## Reproduce and receive the cases

Read `summary` and `cycles` for the workbook result and inspect
`measurement_choice` for the complete grid of delays. The Python
standard library suffices for both numeric calculations. The first
command needs the original workbook listed in the
[PDZ3 receipt](validation/pdz3_cript/manifest.json). Ackredit is
optional and is requested with `--bibtex`.

```bash
allomt_output=$(mktemp -d)
allomt_data=/fast_data_2/MolI/allomt/local_data
export PYTHONPATH=src:examples

python -B -S examples/replay_pdz3_kinetic_cycles.py \
  "$allomt_data/references/pdz3-cript/pnas.2007201117.sd01.xlsx" \
  --output "$allomt_output/pdz3.json"
python -B -S examples/replay_binding_kinetic_controls.py \
  --output "$allomt_output/controls.json"
python -B examples/replay_binding_kinetic_controls.py \
  --output "$allomt_output/credited.json" --bibtex "$allomt_output/controls.bib"
```

[Execution receipt](validation/binding_kinetic_evidence/manifest.json)
records source, tests, exact replay hashes and scope. LandscapeMT and
TopoMT remain at the revisions checked for the preceding milestone
package. The current work uses published observations and one
elementary relaxation model. Native sampling, PFK profiling and clean
installed qualification retain their existing owners.
[Provider checkpoint](cooperativity_energetics.md#provider-and-installation-checkpoint) ·
[AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1)
