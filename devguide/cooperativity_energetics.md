# Cooperativity, finite ligand and matched binding energetics

[AlloMT #102](https://git.uibcdf.org/MolI/allomt/issues/102) follows the
[CAP](cap_camp_cooperativity.md) and [PDZ3 route](pdz3_cript_coupling.md)
tutorials. It adds four reusable operations, checks the limitations of an
occupancy-only inference, and compares thermodynamic signatures under
different interventions. All numerical cases use supplied affinities
and measurements.

## Executed milestones

| Milestone | Evidence |
| --- | --- |
| 1. Assess homotropic coupling | `assess_dimer_cooperativity` corrects for the equivalent-site null and propagates enclosing Kd bounds. Equal, positive, negative and boundary-overlapping controls execute. |
| 2. Challenge mechanistic identifiability | A real positive pair of independent site affinities reconstructs the point polynomial when the association factor is ≤1. The positive-cooperativity control has no such pair. |
| 3. Compare free and total exposure | `predict_dimer_occupancy` evaluates the same binding model at free ligand or solves ligand conservation for declared totals. |
| 4. Infer coupling from three measured fractions | `assess_dimer_population_coupling` cancels unknown free ligand. A censored or missing state leaves the ratio unresolved and earns no method credit. |
| 5. Replay CAP with finite ligand | Four controlled combinations of total dimer and cAMP reproduce the association ratio by inversion. They show the magnitude of treating total ligand as free by mistake. |
| 6. Check energetics and reported signs | `compare_binding_energetics` matches assay context and ligand and checks closure at each point. Reversing the corrected entropy signs in the PDZ3 control fails both closure checks. |
| 7. Compare truncation and phosphorylation | In two separate CRIPT assays, both affinity and entropy change in the same direction. The paired constructs, distinct peptides and reported errors remain explicit. |
| 8. Challenge transfer with a separate peptide | The KKETAV truncation changes affinity in the same direction, with the opposite entropy contribution at the printed points. No new assay or simulation is inferred from this comparison. |
| 9. Execute three entry workflows | [Getting started](getting_started_cases.md) runs paired function, routes with controls and experiment choice outside the checkout using the development profile. |
| 10. Refresh receiving and qualification | [Receiving checkpoint](#provider-and-installation-checkpoint) records the exact provider sources, installed smoke and remaining gates. |

## Work through a dimer example

Use mol/L for both macroscopic sequential Kd values and kJ/mol for returned
energies. A `StepwiseDimerBinding` requires the binding context, ligand and
measurement provenance. The equivalent-site association factor is
`4 Kd1 / Kd2`. Exact point values or the endpoints of the supplied bounded
rectangle determine the direction. A range that touches or crosses one
remains unresolved unless both endpoints equal one. The supplied bounds
are inputs to a sensitivity calculation.

The equivalent independent case gives a factor of one. If the factor is
less than one, the alternative values `a, b` of two independent sites
satisfy `a + b = Kd2` and `ab = Kd1 Kd2`. They generate identical
occupancies for every free concentration. A factor greater than one
makes the discriminant negative. This rules out an independent two-site
polynomial within the declared model.
[Binding polynomial criterion](https://doi.org/10.1016/S0021-9258(18)85018-9) ·
[Original CAP case](cap_camp_cooperativity.md#account-for-the-number-of-ways-each-step-can-occur)

For finite ligand, solve `L_total = L_free + D_total(p1 + 2p2)`, where
`D_total` counts dimers. Point Kd values fix the populations. The four
scenarios use the published CAP point model and two illustrative dimer
totals. They do not assign a concentration convention to an NMR sample.

| Dimer total (µM) | cAMP per dimer | Free cAMP (µM) | One bound | Two bound | Two bound if total is used as free |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 1 | 0.395 | 0.8333 | 0.0824 | 0.9804 |
| 200 | 2 | 26.395 | 0.1316 | 0.8682 | 0.9901 |
| 400 | 1 | 0.398 | 0.8333 | 0.0828 | 0.9901 |
| 400 | 2 | 38.090 | 0.0950 | 0.9049 | 0.9950 |

For a matched **measured** equilibrium sample the inversion is
`4 p0 p2 / p1²`. It uses populations of zero, one and two bound cAMP,
independent of which subunit is occupied. Require all three to be larger
than a caller-declared resolution floor. The four modeled distributions
recover 0.04. This round trip is an algebraic guard. The published NMR
summaries do not supply quantitative populations for this inversion.

## Work through matched calorimetric contrasts

Match conditions and the ligand for each comparison. Supply a 1 mol/L
standard state, temperature, Kd, ΔH and the **total** entropy term
−TΔS. The operation computes ΔΔG from the Kd ratio and checks each
arm against `RT ln(Kd / 1 M) = ΔH + (−TΔS)`. It retains failed
point closures so transcription errors remain diagnosable.

Use the [portable data](validation/cooperativity_energetics/pdz3_itc.json).
Within each paired comparison, subtract reference from perturbed. The
directions in the first two cases use the printed estimate ± printed
error as a sensitivity box. The box carries no confidence level and the
fit terms can share data. A point closure tolerance of 0.15 kcal/mol
was used for the printed values. For KKETAV the original table supplies
point values, with a study-wide variability description. The replay
leaves all box directions unresolved in that case.

| Perturbation and ligand | Kd fold change | ΔΔG | ΔΔH | Δ(−TΔS) |
| --- | ---: | ---: | ---: | ---: |
| Δ7ct, acetylated CRIPT 9-mer | 21.42 | +1.815 | −0.570 | +2.340 |
| pTyr397, acetylated CRIPT 7-mer | 3.89 | +0.805 | −0.230 | +1.020 |
| Δ10ct, KKETAV | 2.40 | +0.519 | +1.000 | −0.400 |

Energy changes are in kcal/mol for comparison with the source tables.
The first two assays are from separate studies. Their enthalpy signs
are unresolved over the supplied boxes. The 2015 correction to the
phosphorylation table gives positive −TΔS for both arms. The sign-reversal
control fails both closures, while corrected values pass. Preserve the
distinct construct, peptide and buffer in the KKETAV assay. Its printed
points challenge transfer of the entropy signature. They do not isolate
which experimental difference explains the change.
[Δ7ct measurements](https://doi.org/10.1073/pnas.0904492106) ·
[Phosphorylation measurements](https://doi.org/10.1074/jbc.M111.272583) ·
[Sign correction](https://doi.org/10.1007/s12551-015-0169-3) ·
[KKETAV source table](https://doi.org/10.1371/journal.pone.0090030.t001)

## Reproduce the comparisons

Run from the checkout. The numeric example requires only Python and
the versioned inputs. The Ackredit command uses the development profile.
Select `--case cap` or `--case pdz3` to replay one group and see just
the references it used.

```bash
output=$(mktemp -d)
PYTHONPATH=src python -B -S examples/replay_cooperativity_and_energetics.py \
  --output "$output/results.json"
PYTHONPATH=src python -B examples/replay_cooperativity_and_energetics.py \
  --case pdz3 --output "$output/pdz3.json" --bibtex "$output/pdz3.bib"
```

The [receipt](validation/cooperativity_energetics/manifest.json) stores
the source and run identities. Inspect the state fractions, closure
residuals and branch-specific attribution in the JSON.

## Provider and installation checkpoint

LandscapeMT remains at `3a2d0341dc41`, the revision previously
unreceived at its native import. TopoMT advanced to `15d50d7d070c`.
The two latest inspected changes expand a molecular provider benchmark
and do not touch the PFK fpocket handoff. The inspected Forgejo release
responses are empty. The existing gate depends on an executable provider
or an owner change relevant to those paths.
[LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7) ·
[AlloMT #88](pending_proposals/landscape_linkage_receiving.md) ·
[TopoMT #206](https://git.uibcdf.org/MolI/topomt/issues/206)

The shared environment runs all three first-use workflows from source.
The isolated installed smoke correctly rejected the editable checkout.
An admitted clean build and complete suite run are still required to
qualify an installation. The interim Linux route and queued GPU recovery
stay with their existing owners.
[AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1) ·
[Forgejo CI](https://git.uibcdf.org/MolI/MolI-git/issues/9) ·
[Slurm and GPU](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/20)
