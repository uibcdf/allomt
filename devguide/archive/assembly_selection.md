---
summary: Select exact allosteric exposures against assembly and optional functional objectives.
issue: uibcdf/allomt#18
status: resolved
opened: 2026-12-03
closed: 2026-12-04
verification: reproduced
area: [scientific-design, p09, p05]
guard: tests/test_assembly_selection.py
normative:
blocked_by: []
supersedes: []
---

# Assembly objectives for candidate selection

## What

Select candidate exposures based on assembly and optional matched function
requirements, with an explicit interval decision for each criterion.
[AlloMT #18](https://git.uibcdf.org/MolI/allomt/issues/18)

## How

For a shared preparation and reference history, evaluate declared bounds on
assembly fractions, shifts, total redistribution, observed functional
change or model residual. Match each candidate's exact treated history.

## Why

The required direction and magnitude may depend on dose, ligands already
present and the intended functional outcome. Keeping assay coverage and
uncertainty visible supports a defensible shortlist.

## What was refuted

A point change alone cannot qualify a candidate when an interval overlaps
a required threshold. A supported signal objective can coexist with an
unresolved functional objective.

## Scope and exclusions

Use supplied comparisons and calibrated or relative-signal measures on
their own bases. The published PKM2 replay tests three exposures using
source workbook profiles. Matched analytic controls exercise joint function
and residual criteria.
[Primary study](https://doi.org/10.1038/s41467-024-51875-9)

## Acceptance criteria

- Preserve exposure identity, measurement basis and original evidence.
- Distinguish passes, failures, uncertainty and mismatches.
- Independently reproduce the published replay from the source workbook.

## Technical closeout

Exact source `d78881e` reproduced 17 profiles from 357 source workbook
cells. FBP satisfies both assembly requirements. NaHS fails the minimum
fraction requirement. The combined exposure remains unresolved. The
additional functional requirement withholds selection of FBP pending
a matched functional result. These decisions concern the declared
tetramer-enriched signal and the illustrative thresholds.

An independent Decimal implementation reproduced all six exposure
decisions. The 193 scoped tests passed, including analytic controls for
matched function, model residual, exposure mismatch and incomplete
distributions. The alternate-unit replay and both prior PKM2 replays
matched their reports byte for byte.
[Execution receipt](../validation/pkm2_assembly_selection_execution.json) ·
[Regression guard](../../tests/test_assembly_selection.py)
