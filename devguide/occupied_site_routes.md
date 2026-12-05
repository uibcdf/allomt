# Route discrimination among occupied allosteric pockets

Use `EnsembleSitePanel.accessible_summary` to compare both methods within the
cases that meet the supplied accessibility baseline. The summary preserves
unresolved reference counts and reports coverage and agreement on the resolved
subset. This view complements the full cohort and its method summaries.

## Abl myristoyl-pocket contrast

Abl inhibitors and activators can occupy the same myristoyl pocket. The
inhibitory conformation folds the terminal αI′ helix back toward the kinase
C-lobe. DPH occupies the same pocket and favors an extended αI helix.
Biochemical and structural reference evidence comes from the published ligand
studies. [Yang et al.](https://pubmed.ncbi.nlm.nih.gov/21338916/) ·
[Helix regulation](https://pmc.ncbi.nlm.nih.gov/articles/PMC11001296/) ·
[Published structural landmarks](https://pmc.ncbi.nlm.nih.gov/articles/PMC13509006/)

The protocol uses measured occupancy as its accessibility input. MolSysMT
matches the annotated bound ligand to at least one of four predefined deep
pocket residues using heavy-atom contacts within 4.5 Å. Structure resolution,
including a missing terminal helix residue, is tracked independently of ligand
occupancy. Reference numbering follows Abl1b. The protocol records the uniform
+19 shift for 3MSS and retains residue names in the correspondence.

AlloMT nominates two upstream paths in the myristoylated template 2FO0
from Phe512 to Lys486 on a Cα graph within 8 Å, excluding adjacent residues
and the terminal endpoint. Both paths end with the same
Lys486-to-Lys527 proximity condition. The maximum for this final step is the
template distance plus the declared 2 Å tolerance, giving 14.59 Å.
This step encodes helix proximity on a coarse structural scale. Every deposit
uses the same routes and distance rules. [Template 2FO0](https://www.rcsb.org/structure/2FO0) ·
[Frozen protocol](validation/occupied_site_route_protocol.json)

## Results

| Deposit | Bound ligand | Pocket anchors observed | Lys486–Lys527 distance | Accessibility only | Joint |
| --- | --- | ---: | ---: | --- | --- |
| 3K5V A | GNF-2 | 4 | 12.76 Å | Meets | Meets |
| 5MO4 A | Asciminib | 4 | 12.95 Å | Meets | Meets |
| 3PYY B | DPH | 3 | 23.68 Å | Meets | Fails |
| 6NPV B | Compound 51 | 4 | 23.48 Å | Meets | Fails |
| 3MSS A | Fragment 2 | 3 | Unobserved | Meets | Unresolved |

The joint call agrees with all four resolved structural references.
Accessibility alone agrees with two. Both methods make a definite call on all
four resolved references. The fragment structure preserves unknown route
support with bounds `[0, 1]`. The terminal-proximity criterion alone gives the
same five outcomes, which locates the discrimination in the shared relay
step. The upstream paths provide the declared structural context.

The deposits include human and mouse constructs with orthosteric ligands.
The contact graphs use protein atoms, and the report records the orthosteric
ligand context. 3PYY and 6NPV use chain B because the tail endpoint has
coordinates there. The score applies to local bent-helix support in these
retrospective deposits. Ligand activity and the allosteric behavior of other
receptors require their own experimental evidence.
[3K5V](https://www.rcsb.org/structure/3K5V) ·
[5MO4](https://www.rcsb.org/structure/5MO4) ·
[3PYY](https://www.rcsb.org/structure/3PYY) ·
[6NPV](https://www.rcsb.org/structure/6NPV) ·
[3MSS](https://www.rcsb.org/structure/3MSS)

## Replay

Run in the development environment with MolSysMT, PyUnitWizard and NetworkX.

```bash
allomt_data_root=/fast_data_2/MolI/allomt/local_data
(cd "$allomt_data_root" && sha256sum --check structures/occupied-site-routes.SHA256SUMS)
PYTHONDONTWRITEBYTECODE=1 python examples/replay_occupied_site_routes.py \
    --structures "$allomt_data_root/structures" \
    --output /path/to/replay-output.json
```

[Replay](../examples/replay_occupied_site_routes.py) ·
[AlloMT #24](https://git.uibcdf.org/MolI/allomt/issues/24)

The shared report and checksum manifest are under
`replays/occupied-site-routes/58d9fb7/` in the shared data root. A second
execution from the exact archive reproduced the report bytes with TopoMT,
PharmacophoreMT and ElastNetMT imports blocked.
[Execution receipt](validation/occupied_site_route_execution.json)

The paired follow-up evaluates the terminal edge as a baseline on the
same frames and uses upstream contact controls to measure the observation
cost of requiring a complete route.
[Complete-route and shared-relay comparison](ensemble_site_relay_panel.md)
