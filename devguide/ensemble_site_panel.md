# Benchmark for state-dependent pocket decisions

Use `evaluate_ensemble_site_panel` to compare a declared joint pocket objective
with the same objective's accessibility criteria. Each reference binds a site
and objective to an expected decision, source and rationale. Each observation
binds the candidate to its route comparison. AlloMT computes one joint
decision per case and reuses its accessibility criteria for the baseline. The
two methods therefore share geometric observations, receptor identities and
frame weights.

Report eligibility, rejection, unresolved evidence, an attempted failure and
an omitted run as distinct outcomes. Correctness uses resolved references.
Report the number of definite calls separately from their agreement. Keep
experimental systems and analytic controls visible through their group
summaries.

## Frozen structural replay

The protocol nominates the site from heavy-atom contacts within 4 Å of the
ligand in a template structure. TopoMT native fpocket4 queries each test
structure with ligands removed. A single detected pocket must contain at least
70% of the template contact residues. An incomplete template footprint yields
unknown availability.

The route family contains the first two loopless shortest paths chosen from
the template alone on a graph of Cα contacts within 8 Å, excluding adjacent
sequence residues. MolSysMT supplies the structure and contacts. AlloMT maps
route nodes by chain, author residue number and residue name and evaluates
those fixed paths in each test deposit. Each deposit contributes one
unit-weight frame. Both criteria require 0.5 support and complete observation
coverage.

- Human glucokinase uses the activator site in 1V4S. The independent 3IMX
  deposit has a different activator in the closed structure. The super-open
  reference is 1V4T. [Kamata et al.](https://pubmed.ncbi.nlm.nih.gov/15016359/) ·
  [3IMX](https://www.rcsb.org/structure/3IMX)
- Human SHP2 uses the SHP099 tunnel in 5EHR. The alternative deposits are the
  closed SHP099-bound E76K variant 6CRG and the open E76K structure 6CRF.
  [5EHR](https://www.rcsb.org/structure/5EHR) ·
  [6CRG](https://www.rcsb.org/structure/6CRG) ·
  [6CRF](https://www.rcsb.org/structure/6CRF)

The positive references identify deposited occupied pockets. The negative
references identify deposited conformations with reorganized pocket
geometry. These labels concern the conformers and the specified opportunity.

## Results and controls

| Case | Reference | Template residues in best pocket | Accessibility only | Joint |
| --- | --- | ---: | --- | --- |
| GCK 3IMX | Eligible | 12 / 14 | Eligible | Eligible |
| GCK 1V4T | Ineligible | 2 / 14 | Ineligible | Ineligible |
| SHP2 6CRG | Eligible | 15 / 15 | Eligible | Eligible |
| SHP2 6CRF | Ineligible | 10 / 15 | Ineligible | Ineligible |
| Analytic, same frame | Eligible | | Eligible | Eligible |
| Analytic, separated frames | Ineligible | | Eligible | Ineligible |
| Analytic, withheld route | Unresolved | | Eligible | Unresolved |

Both template paths survived in all four structural cases. Both methods
therefore made four correct calls with complete coverage in this structural
subset. The separated-frame control shows where the joint rule adds a
distinction even when pocket and route both have support on their own. The
withheld-route control leaves the joint support at `[0, 0.5]` with
half the frame weight observed. The Abl follow-up keeps experimental
pocket occupancy fixed and compares a route whose support varies across the
observed structures.
[Occupied-site route panel](occupied_site_routes.md)

## Replay

Run in the shared development environment with MolSysMT, TopoMT and NetworkX
available. The example takes the declared PDB files and writes a new report.
Use the [shared-data guide](shared_development_data.md) for retained output
paths and scratch closeout.

```bash
allomt_data_root=/fast_data_2/MolI/allomt/local_data
(cd "$allomt_data_root" && sha256sum --check structures/ensemble-site-panel.SHA256SUMS)
PYTHONDONTWRITEBYTECODE=1 python examples/replay_ensemble_site_panel.py \
    --structures "$allomt_data_root/structures" \
    --output /path/to/replay-output.json
```

[Protocol and input pins](validation/ensemble_site_panel_protocol.json) ·
[Replay](../examples/replay_ensemble_site_panel.py) ·
[AlloMT #23](https://git.uibcdf.org/MolI/allomt/issues/23)

The shared report and checksum manifest are under
`replays/ensemble-site-panel/102dfbe/` in the shared data root. The exact
source archive produced identical reports twice.
[Execution receipt](validation/ensemble_site_panel_execution.json)
