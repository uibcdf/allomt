---
summary: Test route discrimination among experimentally occupied allosteric pockets.
issue: uibcdf/allomt#24
status: resolved
opened: 2026-12-05
closed: 2026-12-05
severity: medium
verification: reproduced
area: [scientific-design, p01, p07, p08]
guard: tests/test_ensemble_site_panel.py::test_accessible_summary_excludes_baseline_rejections_and_missing_runs
normative:
blocked_by: []
supersedes: []
---

# Route discrimination among experimentally occupied sites

## What

Compare predicted support for a structural route among deposits in which a
ligand is observed in the same pocket. Account for definite calls, reference
agreement and missing route observations within the accessible cohort.
[AlloMT #24](https://git.uibcdf.org/MolI/allomt/issues/24)

## How

Use the Abl myristoyl pocket and the C-terminal αI/αI′ rearrangement.
Nominate the route in the myristoyl template using the declared relay geometry,
then evaluate inhibitor and activator deposits and a fragment with unresolved
tail coordinates.

## Why

Ligand occupancy alone identifies the site. Both activators and inhibitors
can bind there, creating a contrast for an additional structural criterion.

## Scope and exclusions

Assess one published structural hypothesis in a controlled set of deposited
conformers. MolSysMT supplies molecular correspondence and geometry.
Functional context remains linked to the literature.

## Acceptance criteria

Preserve the same availability evidence across the two methods, separate
coverage from agreement within the accessibility cohort and reproduce
the results with exact input and output hashes.

## Technical closeout

All five Abl structures confirmed ligand occupancy at the same pocket.
The joint criterion matched four resolved references. The accessibility
baseline selected all five and matched two of the four resolved references.
The fragment lacks the terminal Lys527 observation, so its joint support
remains bounded by `[0, 1]`. The terminal distance alone reproduced
the five joint outcomes. The result concerns this retrospective local
relay hypothesis across the declared structures.

Two executions from the exact source archive produced identical reports.
The second blocked TopoMT, PharmacophoreMT and ElastNetMT imports. The
earlier GCK/SHP2 panel matched its archived bytes, and the TcTIM replay
retained its four hypotheses and expected deposited-structure diagnostic.
All 47 scoped regressions passed. Inputs and the exact report were
verified against the shared data manifests.
[Occupied-site replay](../occupied_site_routes.md) ·
[Execution receipt](../validation/occupied_site_route_execution.json)
