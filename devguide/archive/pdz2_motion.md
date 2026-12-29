---
summary: Compare PDZ2 motion networks, contact controls and the response to a local change in stiffness.
issue: MolI/allomt#71
status: resolved
opened: 2026-12-28
closed: 2026-12-28
severity: medium
verification: reproduced
area: [dynamics, networks]
guard: tests/test_motion_network.py
normative: devguide/pdz2_motion.md
blocked_by: []
supersedes: []
---

# Do the motion measures agree on the same PDZ2 samples?

## What

[AlloMT #71](https://git.uibcdf.org/MolI/allomt/issues/71) follows
[the sampling checks](../pdz2_sampling.md) and
[the Val9 intervention](../conformer_stiffness.md). Compare the
Lys38–Lys72 displacement correlation, contact-supported communities
and the signed effect of changing local stiffness.

## How

- Use 96 receptor Cα atoms, all 40 verified runs and a common least-RMSD
  fit to 7QCX model 1. Repeat without Val9, Lys38 and Lys72 in the fit.
  Center each run and each half independently before computing correlations.
- Analyze offsets 449 and 1349 of each 1,800-frame run using scalar
  Gaussian networks at 7 and 8 Å. Scale springs at Val9 by 0.5 and 2.
  Check uniform scaling and the endpoints of the modified springs.
- At each cutoff retain pairs with at least 75% mean contact occupancy
  in every system. Compare violin communities on this shared graph with
  unit-contact controls and first and last edge tie orders. Give runs
  equal weight. Keep crystal and NMR starting families separate.

## Why

A signed pair correlation, a change in community membership and a
response to a specified intervention can give different answers. Their
agreement has to be tested on a common set of residues.

## What was refuted

The NMR deposits and the archived simulations show opposite shifts in
the distance between the two Cα atoms. Geometry alone cannot decide the
sign of the correlation or its mechanical sensitivity.

## Scope and exclusions

The peptide can influence the simulated receptor conformations.
Only receptor nodes enter the analyses. No explicit peptide springs,
mutant predictions, new MD, kinetic or equilibrium estimates, binding
readout or causal biological claims.

## Acceptance criteria

- Build a reusable communication model from separately centered
  fluctuation and contact observations. Check unequal run lengths,
  cancellations, node maps, incomplete evidence and contact controls.
- Execute the comparisons with branch-specific Ackredit records.
  Keep the input identities, signed observations, limitations, portable
  results and reproduction instructions in the case catalogue.

## Outcome

[Motion networks](../pdz2_motion.md) retain signed correlations for
every run. The [analytical tests](../../tests/test_motion_network.py)
check atom reordering, equal weights, cancellation and lost reachability.
The [PDZ2 tests](../../tests/test_pdz2_motion.py) compare direct products
of displacements with a complete PCA reconstruction, verify the two
branches of [scientific credit](../scientific_credit.md#pdz2-motion-networks)
and reconstruct the pair counts from saved memberships.
[MolSysMT #815](https://git.uibcdf.org/MolI/molsysmt/issues/815) tracks
the solver description for the CPU superposition.

Two executions reproduced the [seven tables](../validation/pdz2_motion/).
The average lysine correlation decreases with peptide in both starting
families. The GNM predicts a negative mean for every run at both
cutoffs while 30 of 40 trajectory correlations are positive. Lys38
and Lys72 stay apart in all selected partitions. No unanimous change
in pair membership agrees in direction across the starting families.
The [decision](../pdz2_motion.md#decision) keeps held-out runs and
matched perturbation controls open. The aggregate maps cannot establish
replicate stability or biological causality.
