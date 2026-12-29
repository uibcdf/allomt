---
summary: Compare PDZ2 condition changes with within-condition variation on continuous and community maps.
issue: MolI/allomt#74
status: resolved
opened: 2026-12-29
closed: 2026-12-29
severity: medium
verification: reproduced
area: [dynamics, networks]
guard: tests/test_pair_variation.py
normative: devguide/pdz2_contrast.md
blocked_by: []
supersedes: []
---

# Does the condition contrast survive changes of sample and representation?

## What

[AlloMT #74](https://git.uibcdf.org/MolI/allomt/issues/74) closes the
comparison proposed in [#72](../pdz2_holdout.md). Compare changes in
signed correlations, their magnitudes and pair membership with differences
between two samples of the same condition.

## How

Use the same 40 verified runs. Split each system into two groups of
five using the odd, first and staggered selections fixed in the issue.
Keep the two starting families separate. At 7 and 8 Å select contacts
on the first subset alone and freeze them for both samples. Use both
tie orders. Score the 4,560 pairs and repeat on the shared edges.
For the primary lysine reporter enumerate balanced choices independently
in the two arms.

## Why

A small overlap of lists of changed pairs does not quantify how much
the same-condition samples already differ. Comparing continuous weights
and binary membership can expose which distinctions survive.

## What was refuted

A community assignment can hide an effect of opposite signs on the
underlying motion. The earlier contact-only changes also involved
many shared residues. Pair counts do not provide independent trials.

## Scope and exclusions

These are descriptive comparisons of the same archived trajectories.
No equilibrium, mechanistic, functional or affinity claim. No further
simulation or selection of a winning method by raw distance.

## Acceptance criteria

- Use an aligned, reusable comparison with separate within and between
  estimates, signed products of independent contrasts and analytical
  controls. Reject ambiguous axes or missing data.
- Record method, data and software credit through Ackredit and check
  executed and unexecuted branches.
- Supply portable results, tests, a documented molecular replay and
  a decision about further method development.

## Outcome

The [documented controls and replays](../pdz2_contrast.md) include
[four portable tables](../validation/pdz2_contrast/). Two measurements
from 72,000 frames reproduced the signed maps and bibliography exactly.
The [molecular tests](../../tests/test_pdz2_contrast.py) independently
recover all 84 comparisons using squared differences and symmetric
differences of sets. The [method tests](../../tests/test_pair_variation.py)
exercise sign cancellation, pair alignment, negative estimates and
[Ackredit](../scientific_credit.md#pair-variation).

Signed and magnitude maps both exceed the within-condition baseline
in all six all-pair tests. Only ten of 24 community configurations
do so and only six remain positive for both assignments. The lysine
correlation decreases in every crossing in 30,450 of 31,752 balanced
assignments for crystal starts and 6,244 for NMR starts. Keep the
whole-map and individual observations separate. Defer further PDZ2
work and explore [three-site linkage](../ROADMAP.md#current-scientific-priorities)
on analytical controls.
