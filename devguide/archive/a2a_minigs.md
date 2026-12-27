---
summary: Test a remote agonist site after adding mobile mini-Gs to two A2A receptor copies.
issue: MolI/allomt#45
status: resolved
opened: 2026-12-26
closed: 2026-12-26
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_a2a_minigs.py
normative: devguide/a2a_minigs.md
blocked_by: []
supersedes: []
---

# Mini-Gs and the NECA site of human A2A

## What

[AlloMT #45](https://git.uibcdf.org/MolI/allomt/issues/45) covers the
protein partner calibration in [#41](https://git.uibcdf.org/MolI/allomt/issues/41).
Does adding mini-Gs selectively reduce the distance variance between
Thr88 and Asn253? Both contact NECA across the orthosteric site.
Keep Asn253 to His278 as a secondary comparison.

## How

Use the [protocol](../validation/a2a_minigs_protocol.json) fixed after
inspecting contacts and published competition measurements. Match receptor
positions across [2YDV](https://www.rcsb.org/structure/2YDV) and both
[5G53](https://www.rcsb.org/structure/5G53) copies. Map the full observed
sites first. Choose controls that match the geometry in both copies before
evaluating projected variances. Use the same controls throughout.

Use MolSysMT and BindingMT for the structures and contacts. Compare
the reference, extracted receptor, local reinforcement and mobile partner
in ElastNetMT. Check for six rigid modes, identical receptor edges and the
added spring budget. Verify the reporter projections with balanced loads.
Repeat at both cutoffs with the observed agonist and with common partner
coverage as separate sensitivities.

## Why

[Carpenter et al., Figure 1b](https://doi.org/10.1038/nature18966) measured
agonist competition in membranes. The assay supplies evidence of an
affinity change. Whether the particular model predicts a local change
in variance requires a different measurement.

## What was refuted

An independently measured endpoint can still share contacts with the
perturbation, as in [MBP](../mbp_maltose.md). Test both kinds of contact
before interpreting the site. The reference also differs at four common
positions including residue 89 next to Thr88. Keep the geometric
comparison separate from adding a partner at fixed coordinates.

## Scope and exclusions

The crystal copies share an experiment. Do not pool them as independent
replicates. Preserve unobserved regions, differences in constructs and
the absence of a membrane in the model. No affinity, mechanism, rate or
activation prediction follows from a projected variance.

## Acceptance criteria

Require a replay, raw measurements, source verification, tests and an
execution record. Retain any failed or ineligible comparison. Leave
independent prediction under #41.

## Observed outcome

The [study](../a2a_minigs.md) and [receipt](../validation/a2a_minigs_execution.json)
preserve the negative comparison. The two sites were separate under all
six contact checks. Adding the mobile protein reduced both projected
variances less than the respective matched medians. This held with
explicit NECA, matched mini-Gs coverage and changes in interface weight.
The competition measurement cannot resolve a change of variance.
The [tests](../../tests/test_a2a_minigs.py) cover a selective synthetic
response, a tie, changes of copy order, a direct spring, incomplete
coverage and a shared residue outside the common receptor map.

## MolSysMT input finding for maintainer review

The study uses the original mmCIF. During input selection the legacy
[5G53 PDB](https://files.rcsb.org/download/5G53.pdb) failed on MolSysMT
source `942c8483cfcd63ad5dc864c6caf76323359f27c1` in Python 3.14.10.
The file SHA-256 was
`105a55361d60a5fbf74f772ce80dca3c2b2bb848bd0004c8e9019f130962e6fd`.

```python
from pathlib import Path
import molsysmt as msm

msm.convert(Path("5G53.pdb"), to_form="molsysmt.MolSys", structure_indices=0)
```

Of the SEQADV rows, 20 report deletions with a blank local sequence
number. The first refers to chain C and database residue ASN 897.
In `molsysmt/native/pdb_file_handler.py`, `parse_format33` line 674
applies `int(line[18:22])` to four spaces and raises `ValueError`.
That expression also appears in source
`5be89fb6edc5f723af4c8c6cd532f731b6f6f94d`, inspected only.
MolSysMT owns any reader change. A regression could check both a
deletion without a local number and an ordinary numbered substitution.
The provider report remains unfiled. This finding does not affect the
deposited mmCIF replay.
