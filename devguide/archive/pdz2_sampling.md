---
summary: Verify PDZ2 trajectory boundaries and sampling of the two lysine reporters.
issue: MolI/allomt#70
status: resolved
opened: 2026-12-28
closed: 2026-12-28
severity: medium
verification: reproduced
area: [dynamics, sampling]
guard: tests/test_pdz2_sampling.py
normative: devguide/pdz2_sampling.md
blocked_by: []
supersedes: []
---

# Do the archived PDZ2 trajectories support comparisons across replicas?

## What

[AlloMT #70](https://git.uibcdf.org/MolI/allomt/issues/70) follows
[the NMR comparison](../conformer_stiffness.md). Preserve the two
Lys38 and Lys72 distance reporters. Examine sampling before using
the simulations to compare allosteric methods.

## How

Check the [dataset](https://doi.org/10.5061/dryad.3r2280gf2), all four
topologies and time series against the [study](https://doi.org/10.1371/journal.pone.0265194).
Separate free and peptide-bound simulations and crystal and NMR starting
structures. Require explicit evidence of run boundaries. Check the
domain sequence, reporter mapping and coordinate units before measuring.
Compare first and second halves of each verified run, run-to-run spread
and sensitivity of the condition contrast to starting structure.

## Why

The structure study showed different geometry shifts for Cα and NZ.
Adjacent frames and equal time labels across different conditions cannot
establish independence or a pairing.

## What was refuted

The zip directory lists four merged trajectories. The number of files
alone does not establish the number of independent runs.

## Scope and exclusions

Use the archived simulations and fixed geometric observables. Exclude
new dynamics, new kinetic or free-energy estimators, assignment of NMR
state populations, mutation predictions and binding free energies.

## Acceptance criteria

- Record checksums, time units, model correspondence and every retained
  or rejected segment with the basis for that decision.
- Document the test cases, include malformed sampling controls, verify
  the live computation and distinguish executed software, data and methods.
- Explain what can be compared and how missing or mixed sampling limits it.

## Outcome

The [sampling record](../pdz2_sampling.md) documents the checksum,
observed resets, time grid and atom mapping. The
[reader](../../examples/_pdz2_trajectory.py) accepted all 40 runs and
checked each of the 72,000 frames. The [run table](../validation/pdz2_sampling/runs.csv)
retains the six successive block means for each reporter per run.
The [offline comparison](../../examples/replay_pdz2_sampling.py)
reproduces the [four contrasts](../validation/pdz2_sampling/contrasts.csv).

The Cα contrast stays negative across starting families, halves and
independent omissions. It is positive between the NMR deposits in
[#69](../conformer_stiffness.md). For crystal starts, removing the
second peptide run reverses the NZ contrast. This run passed all checks.
The [tests](../../tests/test_pdz2_sampling.py) guard the observations,
malformed controls and shared Ackredit registration.

These checks support descriptive comparisons across the archived runs.
The native extension for LandscapeMT was unavailable. Autocorrelation,
effective sample size and equilibrium diagnostics remain open under
[LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7).
