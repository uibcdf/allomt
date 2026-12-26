# Does one pocket recover the interface?

Use `required_subunits` in [`evaluate_site_recovery`](../src/allomt/site_recovery.py)
when a structural match has to include residues from every side of an
interface. With this option, the best pocket for the TcTIM BTS site
changes from POC-5 to POC-1. The two new dimers keep their original
best matches. Their similar Jaccard scores hide a difference of more
than 20 percentage points in the fraction of reference residues recovered.

[AlloMT #37](https://git.uibcdf.org/MolI/allomt/issues/37) ·
[Protocol](validation/interface_site_protocol.json) ·
[Portable candidates](validation/interface_site_candidates.json) ·
[Execution receipt](validation/interface_site_execution.json)

## Use the criterion

This small control has a pocket on subunit A and a larger pocket
spanning A and B. The supplied groups use zero-based indices on the
prepared receptor. Each atom in this control represents one group.

```python
import allomt as am

analysis = am.analyze_candidate_sites(
    {},
    receptor=am.ReceptorContext("example", "A+B", tuple(range(8))),
    sites={"small": (0, 1), "wide": (0, 1, 2, 3, 4, 5)},
    geometry_scores={"small": 2.0, "wide": 1.0},
    functional_atoms=(6,),
    control_regions={"control": (7,)},
)
site = am.ReferenceMapping("direct", "control", 3, (0, 1, 2))
whole = am.evaluate_site_recovery(analysis, [site], top_k=1)
interface = am.evaluate_site_recovery(
    analysis,
    [site],
    top_k=1,
    required_subunits={"direct": {"A": (0, 1), "B": (2,)}},
)
assert whole.matched_sites == ("small",)
assert interface.matched_sites == ("wide",)
assert interface.rankings[0].outcome == "rank_miss"
assert interface.overlaps[0].mapped_recall_by_subunit == {"A": 1, "B": 0}
```

The small pocket scores 2/3 by Jaccard. The wide pocket scores 3/6
and ranks second by geometry. Filtering before taking the maximum
lets the wide pocket qualify. The ranking stays fixed.

### Mapping and missing data

Supply one partition for each mapping label. Inside each partition,
give each subunit a distinct label and a sequence with one group index
per expected residue. Use `None` for an unmapped position. For example,
`{"direct": {"A": (0, None), "B": (2,)}}` goes with three expected groups
and `mapped_groups=(0, 2)`. The caller verifies subunit membership and
any equivalence between chains. The operation checks that the partitions
account for exactly the expected and mapped groups without duplicates.
Invalid partitions raise `ValueError`. Pass separate calls for different
source definitions of the site.

- **Mapping coverage** divides mapped positions by expected positions.
  Every subunit needs at least one mapped position and must meet
  `min_reference_coverage` (default 0.5). In the example with a gap, A
  has coverage 1/2 and B has 1/1. A stricter floor of 0.75 would leave
  this mapping unresolved even though both chains have coordinates.
- **Mapped recall** divides shared groups by mapped groups. Each subunit
  must have positive recall within the same pocket and mapping. Hitting
  one of nine residues is sufficient for that side by default. A 50%
  mapping floor does not require recovering half the contacts. The
  optional [`min_subunit_recall`](subunit_recall.md#set-the-criterion)
  controls how many mapped residues a pocket must recover on each side.
- **Jaccard** divides shared groups by the union of the pocket and
  mapped reference. Pocket size counts distinct receptor groups.
  Keep all eligible pairs tied at the largest positive Jaccard meeting
  `min_jaccard`. The earliest available rank of a matched pocket decides
  recovery for each method. No ranks are recomputed after filtering.

`InterfaceSiteRecovery.coverage_by_subunit` retains every mapping.
`InterfaceOverlap` rows retain the size, mapped recall per subunit and
`covers_all_subunits` decision for each pocket on every eligible mapping.
One-sided hits remain inspectable. If no mapping qualifies, methods
report `reference_unresolved`. If none of the pockets qualifies on a
resolved reference, they report `not_detected`. Missing ranks remain
`unranked`. The existing whole-site result and its serialized fields
remain unchanged when the argument is omitted.
[`summarize_recovery_panel`](../src/allomt/recovery_panel.py) rejects
mixed criteria. Summarize each mode separately.

## Results on fixed candidates

We fixed [the procedure and inputs](https://git.uibcdf.org/MolI/allomt/src/commit/cad03d89711c7c7105a8d6329ed18ce5c9b443f0/devguide/pending_proposals/interface_site_recovery.md)
after checking contacts and before computing new pocket rankings.
For each pair we used biological assembly 1, frame 0, and one specified
ligand instance in the bound file. MolSysMT reads heavy-atom contacts
within 4 Å without periodic images. Native TopoMT `fpocket4` detects
pockets on the two protein chains of the other structure without that
modulator. Geometry ranks use descending detector scores with ties.
The threshold is top three, positive Jaccard and a mapping floor of 0.5.

| Case | Pockets | Best match requiring both sides | Geometry rank | Pocket size | Recall by source subunit | Total mapped recall | Jaccard |
| --- | ---: | --- | --- | ---: | --- | --- | --- |
| Glycogen phosphorylase B, new homodimer | 83 | POC-14 and POC-15 | 14 and 15 | 20 each | 2/9 and 7/9 | 9/18 = 50.0% | 9/29 = 0.310 |
| GluN2A/GluN1 domains, new heterodimer | 37 | POC-1 | 1 | 34 | 6/10 and 6/7 | 12/17 = 70.6% | 12/39 = 0.308 |
| GluA2, previous homodimer | 22 | POC-1 | 1 | 72 | 11/11 and 12/12 | 23/23 = 100% | 23/72 = 0.319 |
| TcTIM, ROAD definition | 23 | POC-1 | 1 | 22 | 2/2 and 1/1 | 3/3 = 100% | 3/22 = 0.136 |
| TcTIM, Q-BioLiP definition | same 23 | POC-1 | 1 | 22 | 1/1 and 1/1 | 2/2 = 100% | 2/22 = 0.091 |

**One of the two new cases recovered the reference in the top three
under either rule.** In the homodimer the tied candidates correspond
to opposite copies. The first two geometry ranks each hit one side
at a time. The best matches cover only two residues on one side and
seven on the other. In the heterodimer the first pocket hits six
residues on each side. The highest mapped recall and best Jaccard
identify the same pockets in both new cases and in GluA2.

The [earlier TcTIM comparison](site_recovery_references.md) is a
development control. With both correspondences allowed, the unconstrained
maximum selects POC-5, size 8, with recall 2/3 or 1/2 and geometry
rank 5. Requiring both sides selects POC-1, the highest-recall pocket.
Functional PRS changes from a match at rank 3 to a miss at rank 4.
Only this control includes earlier mechanical rankings. Neither the
two definitions nor the equivalent mappings add independent cases.

## Correspondence and limits

The pinned [PDB archive inputs](https://www.wwpdb.org/about/usage-policies)
use assembly chain identifiers and author residue numbers. Ligand chain
identifiers below give mmCIF label and author chains in that order.
All declared site groups map. Whole-chain counts below refer to
matching Cα positions with the same residue name and number in both
structures. The report retains the bound positions lacking such matches.

- [2GPN](https://www.rcsb.org/structure/2GPN) and
  [1C50](https://www.rcsb.org/structure/1C50) represent rabbit muscle
  glycogen phosphorylase. We use CHI 920 on C/A, then compare A and
  A-2 directly and exchanged. The second copy is a symmetry alternative.
  Each correspondence matches 802 of 830 resolved bound positions per
  subunit. The receptor contains modified residue LLP680. MolSysMT
  reported a missing template and inferred bonds for that group. The
  amino-acid selection excludes it. [Binding site study](https://doi.org/10.1016/S0969-2126%2800%2900144-1)
- [5H8F](https://www.rcsb.org/structure/5H8F) and
  [5KCJ](https://www.rcsb.org/structure/5KCJ) are human ligand-binding
  domains. We use GNE6901 (6RM 302 on F/B), preserving GluN2A on A
  and GluN1 on B. Matching positions are 274/279 and 279/280.
  Both files contain glutamate and glycine. The comparison concerns
  the presence of the modulator in these domains.
  [Modulator study](https://doi.org/10.1016/j.neuron.2016.01.016)
- [6GIV](https://www.rcsb.org/structure/6GIV) and
  [6HCC](https://www.rcsb.org/structure/6HCC) repeat the
  [GluA2 control](validation/residue_holdout_panel.json) with FXW 301
  on C/A. Chains A and B map to A and A-2 or the exchanged copies,
  with 262/264 positions per chain. GluA2 and the NMDA domains share
  the broad ionotropic glutamate receptor family. GluA2 stays outside
  the two new cases.

The coordinate runs also reported missing GLY and GLU templates.
The verification checks every pocket atom against the declared chains
and amino-acid selection, and reproduces the contacts and original
indices. Bond perception and ligand chemistry remain unqualified.
The two new systems belong to different families from each other and
from TcTIM. The NMDA example is related to a historical control. No
learned predictor or training split is evaluated. This exercise tests
a structural criterion. It cannot establish general predictive gain,
affinity or functional modulation.

## Reproduce

The [example](../examples/replay_interface_site_recovery.py) reads
pinned group counts, original atom and group memberships, positions and
ranks. Inspect `positive_overlaps` and `highest_recall` alongside
`whole_site` and `every_subunit`. Check the output hash against the
[receipt](validation/interface_site_execution.json).

```bash
work=$(mktemp -d)
PYTHONPATH=src python -B -S examples/replay_interface_site_recovery.py "$work/sites.json"
sha256sum "$work/sites.json"
```

For the coordinate check use the development environment and the
[shared structures](shared_development_data.md). Other hosts can obtain
the six files from the RCSB download URL and filenames in the protocol.
The optional check rebuilds the three assembly pairs and requires the
same memberships, mappings and ranks. A changed input or cohort stops
the replay. The existing TcTIM inputs have their own
[verification route](site_recovery_references.md#reproduce).

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python -B examples/replay_interface_site_recovery.py "$work/verified.json" \
    --structures /fast_data_2/MolI/allomt/local_data/structures
cmp "$work/sites.json" "$work/verified.json"
```

Both commands require a new output path. Remove the temporary reports
after inspection. The public criterion operates on existing AlloMT
records with dimensionless counts and fractions. It adds no provider,
external service, installation requirement or application policy.
