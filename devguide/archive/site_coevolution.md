---
summary: Compare candidate and functional residues across homologs and distinguish dynamic communities.
issue: MolI/allomt#65
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [evolution, statistics]
guard: tests/test_site_coevolution.py
normative: devguide/site_coevolution.md
blocked_by: []
supersedes: []
---

# Which residue associations stand out in a family alignment?

## What

[AlloMT #65](https://git.uibcdf.org/MolI/allomt/issues/65) follows the
[method audit](../METHOD_AUDIT.md) with a sequence comparison and the
researcher's literature question about the violin model.

## How

Map two predefined regions onto an aligned reference. Estimate mutual
information and its average product correction across an explicit
background. Assess sensitivity to sequence redundancy. Trace the
dynamic community interpretation to its original studies.

## Why

Co-occurrence in homologs and coordinated motion in a protein answer
different questions about a candidate site. A pair of residues might
show either, both or neither.

## What was refuted

The [violin model](../research/violin_model.md) describes correlated
motion in protein ensembles. A high covariation score in a family
alignment cannot establish that residues share a dynamic community.

## Scope and exclusions

Use supplied alignments and synthetic controls. Exclude sequence search,
alignment construction, inference of direct interactions and molecular
validation. Review the dynamic method without claiming execution.

## Acceptance criteria

- Preserve residue identity, column coverage and unavailable comparisons.
- Verify raw and corrected information, redundancy and limitations under
  common ancestry on reproducible controls.
- Exercise scientific credit with Ackredit and link primary sources for
  the violin model.

## Outcome

The [site comparison](../../src/allomt/site_coevolution.py) preserves
unmapped residues, gaps and conserved columns. The [controls](../site_coevolution.md#what-the-controls-show)
give an apparent 0.0925 bits between independent factors after repeating
one row. Identity weighting restores zero. In another interpretation
of the same balanced table, a lineage label retains a positive residual.

The [regression tests](../../tests/test_site_coevolution.py) check
off-diagonal averaging, sign, overlapping sequence neighborhoods,
unavailable scores and real method capture. The [literature note](../research/violin_model.md)
records the PKA experiments and the distinction between graph paths,
dynamic communities and evolutionary evidence.
