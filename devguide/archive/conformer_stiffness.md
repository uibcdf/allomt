---
summary: Test local spring perturbations across saved villin, Trp-cage and PDZ2 conformations.
issue: MolI/allomt#69
status: resolved
opened: 2026-12-28
closed: 2026-12-28
severity: medium
verification: reproduced
area: [dynamics, networks]
guard: tests/test_conformer_stiffness.py
normative: devguide/conformer_stiffness.md
blocked_by: []
supersedes: []
---

# Which perturbation responses persist across conformations?

## What

[AlloMT #69](https://git.uibcdf.org/MolI/allomt/issues/69) extends the
[single-geometry study](../violin_stiffness.md) to matched conformers.

## How

Repeat the villin scan across the 20 saved frames. Use Trp-cage models
1, 13, 26 and 38 as a small NMR control with groups at positions 5 and 15.
For PDZ2 use all 40 models in each of 7QCX and 7QCY on chain A, residues
1 through 96. Preserve the deposited model numbers. Probe the change in
the signed Cα correlation of Lys38 and Lys72 when the springs at Val9
are halved or doubled at 7 and 8 Å. Check whether the perturbed springs
touch either reporter. Compare Cα and NZ geometry independently.
Time a community comparison on the first deposited model before scaling.

## Why

A change shared by numerical settings on one geometry may depend on
that geometry. The PDZ2 study identifies two lysines near the binding
groove. A response at these reporters tests model sensitivity to a
change elsewhere in the domain.

## What was refuted

7QCY represents the bound condition and contains only the receptor.
The PDB model numbers alone cannot specify open and closed states.

## Scope and exclusions

These are structural tests. No independent replicas, rates, populations,
direct peptide contacts, binding response or mutation energetics are inferred.
The external trajectory archive is a follow-up.

## Acceptance criteria

- Verify pinned input identities, atom maps, settings, controls and outcomes.
- Keep structural and mechanical observations distinct. Register scientific
  and data credit on the executed branches.
- Provide runnable test cases, a CPU receipt and regression guards, with
  conservative interpretation and explicit limits on sampling.

## Outcome

The [test cases](../conformer_stiffness.md) and
[evidence tables](../validation/conformer_stiffness/) cover the
analytical path, villin, Trp-cage and two PDZ2 comparisons. The
[replay](../../examples/replay_conformer_stiffness.py) verifies input
digests and distinguishes deposited coordinates from calculated
correlations. The [reporter scan](../../src/allomt/violin_stiffness.py)
retains every prespecified pair regardless of community assignment.

The earlier Leu42–Ser43 joins recurred together only in frame zero.
In 7QCY the two cutoffs each produced 28 positive responses under a
twofold Val9 perturbation. The [guard](../../tests/test_conformer_stiffness.py)
matches the signs within each model, exposing 22 reversals. The
magnitude check leaves only two above 0.0001 at both cutoffs. The
[mechanical tests](../../tests/test_violin_stiffness.py) cover changed
node order, incomplete networks and selective attribution. Independent
simulations and experimental comparison remain separate work.
