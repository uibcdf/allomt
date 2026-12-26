# Which 1TCD pocket recovers both sides of the BTS site?

**POC-1 covers both sides under the deposited chain correspondence.**
It ranks first by geometry and fourth by functional PRS. When chain
exchange is allowed, the highest Jaccard belongs to POC-5, ranked fifth
by geometry and third by functional PRS. Its reference contacts are all
on receptor chain B. Omitting A:Phe75 changes the overlap scores but
leaves these decisions intact.

This is one TcTIM development case, evaluated on 2026-12-26 under
[AlloMT #35](https://git.uibcdf.org/MolI/allomt/issues/35).
[Runnable example](../examples/replay_site_recovery_references.py) ·
[Recorded candidates](validation/site_recovery_candidates.json) ·
[Execution receipt](validation/site_recovery_references_execution.json)

## What counts as recovery?

The [original panel](validation/design_panel.json) detects all 23 pockets
on apo [1TCD](https://www.rcsb.org/structure/1TCD) with native TopoMT
`fpocket4`. The panel ranks them by geometry, functional perturbation
response scanning (PRS) and functional response relative to controls.
The mechanical comparisons use the same six ElastNetMT settings, combining
8, 10 and 12 Å cutoffs with 5 and 10 modes. The functional receivers are
the Cα atoms of Lys14, His96 and Glu168 on each subunit. Neither BTS
definition enters pocket detection, ranking or selection of receivers.

[`evaluate_site_recovery`](../src/allomt/site_recovery.py) selects the
largest positive Jaccard among eligible candidate and mapping pairs,
retaining ties. Jaccard divides the number of shared groups by the size
of the union. The panel requires at least half the reference to map,
sets the Jaccard floor to zero and checks whether a match ranks in the
top three. We score each definition separately. For each one we run
the deposited mapping, the exchanged mapping and both as alternatives.
A single call combining the two sources would let one definition win
over the other.

The extra **two-chain check** asks whether one pocket shares at least
one reference residue on each chain under a single mapping. It never
combines hits across pockets or mappings. The report gives the matching
IDs in `both_chain_sites`. An empty list means no qualifying pocket.
A null value means the mapping was ineligible or a chain had no mapped
reference residue. This diagnostic leaves the public scoring rule intact.

## Results on the same 23 candidates

Ranks are given in the order geometry, functional PRS and control contrast.
The table includes every positive overlap. Pocket size counts distinct
receptor groups. A fraction in a source column gives the intersection
over the union, followed by its decimal value.

| 1SUX to 1TCD | Pocket | Size | Ranks | ROAD | Q-BioLiP | Shared residues on 1TCD |
| --- | --- | ---: | --- | --- | --- | --- |
| A→A, B→B | POC-1 | 22 | 1, 4, 15 | 3/22 = 0.136 | 2/22 = 0.091 | A:Arg71, A:Phe75 (ROAD only), B:Tyr102 |
| A→B, B→A | POC-1 | 22 | 1, 4, 15 | 1/24 = 0.042 | 1/23 = 0.043 | A:Tyr102 |
| A→B, B→A | POC-5 | 8 | 5, 3, 16 | 2/9 = 0.222 | 1/9 = 0.111 | B:Arg71, B:Phe75 (ROAD only) |
| A→B, B→A | POC-18 | 9 | 18, 5, 19 | 1/11 = 0.091 | 1/10 = 0.100 | A:Tyr102 |

With deposited chains, POC-1 recovers all mapped residues for both
definitions. Only geometry puts it in the top three. With exchanged
chains, no pocket hits both sides. The smaller POC-5 covers two of
three ROAD residues or one of two Q-BioLiP residues. Its smaller union
lets it outrank the complete match when both mappings compete. Only
functional PRS puts POC-5 in the top three. The [prior panel result](validation/design_panel_execution.json)
is reproduced under its original equivalence rule.

The lead over the next best pair shrinks from 0.086 to 0.011 when
A:Phe75 is omitted. None of these three pockets overlaps a functional
receiver group. The other 20 pockets have zero reference overlap under
either mapping. Their functional status remains unknown.

## Identity and coverage

The pinned [1SUX](https://www.rcsb.org/structure/1SUX) structure has
one BTS instance at author chain B, residue 401, with no insertion code.
The 4 Å heavy-atom contact check in the panel and
[PDBe bm8](https://www.ebi.ac.uk/pdbe/api/pdb/bound_molecule_interactions/1sux/bm8)
agree with [ROAD](https://github.com/WeiVen-Tee/ROAD-database/tree/7b22ebc2abc6b7cf2fbeea1a1a17f1178deca9d8/ROAD_DATA)
`1SUX_B401BTS`. [Q-BioLiP](https://yanglab.qd.sdu.edu.cn/Q-BioLiP/)
`BL554375`, assembly `1sux_1`, site `BS06`, omits A:Phe75.
[Sabueso's comparison](https://git.uibcdf.org/MolI/sabueso/src/commit/c75be3c192bcb3e2682813fc16fe95f311549909/devtools/compare_1sux_sites.py)
joins the Q-BioLiP export to its query response to recover the author
locator. The export alone lacks it. Waters and sulfates stay separate.

Both PDB files specify a dimer for assembly 1 with the identity transform
on chains A and B (REMARK 350). Their DBREF records map both chains to
P52270, residues 1–251 in 1SUX and 3–251 in 1TCD. ROAD supplies no
assembly identifier in this table. We project its author labels onto
PDB assembly 1. Cross-provider assembly equivalence remains unverified.

| Source residue | Deposited 1TCD group | Exchanged 1TCD group |
| --- | --- | --- |
| A:Arg71 | A:Arg71, 67 | B:Arg71, 316 |
| A:Phe75 | A:Phe75, 71 | B:Phe75, 320 |
| B:Tyr102 | B:Tyr102, 347 | A:Tyr102, 98 |

Group indices are zero-based on the original 1TCD receptor. All site
residues map under both correspondences. Coverage on source A and B is
2/2 and 1/1 for ROAD, 1/1 and 1/1 for Q-BioLiP. The whole-chain check
matches residue name and author number for all 497 resolved 1TCD Cα
positions. Each 1SUX chain has 250 Cα positions. Transfer to 1TCD A
covers 248 and loses Ala2 and Ser3. Transfer to B covers 249 and loses
Ala2. Met1 is already unresolved on both 1SUX chains.

An independent MolSysMT check superposed the 497 matched Cα pairs as
one dimer with `get_least_rmsd` on frame 0, preserving 1SUX order in
both selections. PyUnitWizard conversion to angstroms gave 0.397 Å
as deposited and 0.941 Å after exchange. Both mappings were retained
as specified in the panel. The lower deviation did not select a winner.

## Resource decisions

- **Use the PDB contacts and the two verified definitions for this
  sensitivity check.** The [PDB archive](https://www.wwpdb.org/about/usage-policies)
  permits reuse under CC0. The replay derives both lists from the existing
  PDB reference and the omission specified in #35. Keep the original
  [ROAD](https://doi.org/10.1002/pro.70845) and
  [Q-BioLiP](https://doi.org/10.1093/gpbjnl/qzae001) records in Sabueso's
  internal archive. Separate rights to redistribute the tables remain
  unverified. PDBe provides a contact cross-check on the same structure.
- **Defer ASD acquisition to Sabueso.** [ASD2023](https://doi.org/10.1093/nar/gkad915)
  includes predictions such as the Human Allosteric Pocketome. Exclude
  potential sites from reported positive labels. Require the release,
  modulator identity, evidence, assayed construct and mapped site.
  [Sabueso's access review](https://git.uibcdf.org/MolI/sabueso/src/commit/c75be3c192bcb3e2682813fc16fe95f311549909/devguide/pending_proposals/historical_provider_reactivation.md)
  records the missing authorized artifact. The [ASD notice](https://mdl.shsmu.edu.cn/ASD/module/download/js/download.js)
  requires an application, limits use to research and prohibits third-party distribution.
- **Exclude ASBench as an independent PASSer test set.**
  [ASBench](https://doi.org/10.1093/bioinformatics/btv169) selected
  235 core complexes from ASD v2.0 and a nested 147 in Core-Diversity.
  The [download notice](https://mdl.shsmu.edu.cn/asbench/module/download/download.js)
  restricts use to research and prohibits third-party distribution.
  The [PASSer paper](https://doi.org/10.1093/nar/gkad303) describes
  90 ASD proteins for Ensemble and inclusion of 138 Core-Diversity
  proteins for AutoML, with 204 proteins after deduplication.
- **Defer AlloBench as a candidate source of family-separated cases.**
  [AlloBench](https://pmc.ncbi.nlm.nih.gov/articles/PMC12059942/)
  also draws on ASD, using the 2023 edition. Its 100-structure test set
  excludes UniRef50 clusters for 268 accessions identified from training
  resources. That filter applies to the subset. Its Table 1 attributes
  the AutoML training sources to Rank as well, while PASSer describes
  a separate 80/20 ASD split for Rank. Verify the actual model and
  split lists before claiming independence. The [code license](https://github.com/djmaity/allobench)
  leaves upstream data rights to check. Neither TcTIM membership nor
  absence of TIM-family overlap has been established for those splits.
- **Defer PASSer execution.** No structure was submitted. For a future
  comparison, record the server and model version, proposed
  `rank` (LightGBM relevance), exact 1TCD preparation, assembly 1 and
  requested chains `A,B`. Ensemble and AutoML report probabilities.
  The [tutorial](https://passer.smu.edu/tutorial/) and
  [API](https://passer.smu.edu/apis/) describe multi-chain inputs and
  `top=all` for all pockets. Verify the returned chains, residue
  numbering, unmapped positions and pocket coverage before comparing
  methods. Actual coverage and analyzed chains are unknown. Compare
  separate detectors as separate workflows unless the candidate axes
  can be matched.

ROAD's [geometric label](https://github.com/WeiVen-Tee/ROAD-database/blob/7b22ebc2abc6b7cf2fbeea1a1a17f1178deca9d8/ROAD_DATA/nonredundant_sites_annotated_enriched_fields.txt)
comes from 6.62 Å to its functional set, beyond its 5 Å threshold.
The [primary study](https://pubmed.ncbi.nlm.nih.gov/15321726/) reports
activity loss and distinguishes the single crystallographic ligand
from the stoichiometry implicated in inactivation. Localization and
ranking alone cannot infer modulation, direction or affinity. No
BindingMT prediction is needed for this check. An energetic comparison
would require a verified ligand state, binding stoichiometry, receptor
preparation, experimental endpoint and matching conditions.

## When to expand

First fix the endpoint for an independent panel. If the question
requires both subunits, report the rank of a candidate hitting both
sides alongside the existing Jaccard result. Predeclare allowable chain
exchanges, mapping coverage, cutoff and comparator before observing
new rankings. Obtain authorized split inventories and group by
accession, homologous family and equivalent sites across PDB entries.
Keep all copies of TcTIM in development. Include additional dimers with
separately documented bound and apo correspondence, retain missing
chains and detector failures, and report paired results by family.
Two definitions on this dimer supply one sensitivity case.

## Reproduce

From the checkout root, the portable replay needs only Python and
`src`. It reads the [fixed inputs](validation/site_recovery_candidates.json)
and writes a new file. Compare its SHA-256 to `report_sha256` in the
[receipt](validation/site_recovery_references_execution.json).

```bash
work=$(mktemp -d)
PYTHONPATH=src python -B -S examples/replay_site_recovery_references.py "$work/sites.json"
sha256sum "$work/sites.json"
```

To check the cohort from coordinates, use the panel's development
environment and [shared inputs](shared_development_data.md).
`--structures` repeats the original detector and rankings, then
requires exact agreement on receptor axes, correspondence, candidate
atoms and groups, controls, receivers and ranks. The compact record
stores the atom count of each consecutive original group. Raw scores
and matrices are outside this comparison. `--comparison` separately
verifies the pinned Sabueso report and both author-label lists.
Either flag works independently. An input mismatch stops the run.

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python -B examples/replay_site_recovery_references.py "$work/verified.json" \
    --structures /fast_data_2/MolI/allomt/local_data/structures \
    --comparison /fast_data_2/MolI/sabueso/local_data/validation/road-1sux-2026-12-14/comparison.json
cmp "$work/sites.json" "$work/verified.json"
```

Remove the temporary reports after inspection. The two verification
options exercise existing local workflows. This study adds no provider,
service call, runtime dependency or public API.
