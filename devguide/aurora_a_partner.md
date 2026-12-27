# Does explicit TPX2 explain the response of the Aurora A activation loop?

**The mobile peptide failed the prespecified mechanical test.** At
fixed kinase coordinates, adding TPX2 reduced the relative fluctuation
of Leu225 and Ser284. Most pairs at similar distances showed a larger
decrease. At the longer cutoff even a receptor-only model with stronger
local springs gave a larger decrease.

[AlloMT #41](https://git.uibcdf.org/MolI/allomt/issues/41) ·
[Plan fixed before scoring](https://git.uibcdf.org/MolI/allomt/src/commit/00e5f292c71693aa71df7ed786b5877f5ee6ad0f/devguide/pending_proposals/aurora_a_partner.md) ·
[Protocol](validation/aurora_a_partner_protocol.json) ·
[Observations and node maps](validation/aurora_a_partner_observations.json) ·
[Execution receipt](validation/aurora_a_partner_execution.json)

## What changes when we include the peptide?

The table gives **dimensionless mean-square relative displacement**
of the two reporter nodes. Each row uses a separate Gaussian network
model (GNM) contact cutoff. Compare columns within each row.

| Cutoff | A · 1OL7 without TPX2 | B · 1OL5 kinase alone | I · B with stronger interface springs | C · 1OL5 with mobile TPX2 |
| --- | ---: | ---: | ---: | ---: |
| 7.5 Å | 0.513779 | 0.593860 | 0.593515 | 0.582621 |
| 10 Å | 0.216188 | 0.240730 | 0.238128 | 0.238399 |

**Changing coordinates and adding the peptide have opposite effects.**
B exceeds A by 15.59% and 11.35%. Adding the peptide to B only partly
offsets that difference. C exceeds A by 13.40% and 10.27%. A and C
come from separate crystals, so this contrast includes all differences
between those structures. Only B and C have identical kinase coordinates
and internal springs.

| Cutoff | Decrease from B to C | Decrease from B to I | Median decrease from B to C in controls | Controls with smaller decreases |
| --- | ---: | ---: | ---: | ---: |
| 7.5 Å | 1.893% | 0.058% | 4.652% | 1/10 |
| 10 Å | 0.968% | 1.081% | 2.699% | 0/10 |

We required the decrease from B to C to exceed both comparators at both
cutoffs. Adding positive springs to a fixed connected graph can reduce
internal fluctuations throughout the system. A decrease alone provides
little evidence of a preferential response at the reporter. At half
and double the cross-interface spring weight, the decreases were
1.197% and 2.708% at 7.5 Å, and 0.621% and 1.418% at 10 Å. All four
remained below the corresponding control medians. The implicit model I
matches the total added cross weight only in the unit-weight comparison.

## Which atoms and contacts count?

[1OL7](https://www.rcsb.org/structure/1OL7) and [1OL5](https://www.rcsb.org/structure/1OL5)
are human Aurora A 122–403 structures from
[Bayliss et al.](https://doi.org/10.1016/S1097-2765(03)00392-7).
Both contain ADP and phosphorylated Thr287 and Thr288. They have two
and three magnesium ions, respectively. The latter also has three
sulfates. We omitted all nonpolymer species including water from the
networks. A is free of TPX2 and still contains ADP in the source file.
Only protein geometry conveys the effects of the chemical state.

- Each assembly uses the deposited identity operation. Frame zero, no
  periodic images and the same ordered 261 chain A Cα atoms (127–387)
  define the receptor in all models. The observed Cα ranges were
  127–389 and 123–387. Both phosphothreonines are present on both axes.
- Of the 43 residues of TPX2 on chain B, 29 have Cα coordinates,
  at positions 7–21 and 30–43. No missing atoms or links across the
  gap were built. Leu22 contributes a nitrogen to the heavy-atom
  inventory only. The [provider checks](ECOSYSTEM.md#aurora-a-and-tpx2)
  cover sequence identity, contact counts, atom correspondence and
  limitations on chemical interpretation.
- At 4.5 Å, BindingMT found 487 heavy-atom pairs in 63 residue pairs
  involving 31 kinase and 19 TPX2 residues. Neither reporter pair touches
  TPX2 by this criterion. We also excluded a reporter from remote
  interpretation whenever a network edge directly reached either end.

| Cutoff | Receptor edges A / B | TPX2 internal edges | Cross edges by segment | Kinase / peptide nodes with cross edges | Edges reinforced in I |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7.5 Å | 1130 / 1143 | 67 | 28 + 9 | 18 / 17 | 24 |
| 10 Å | 2256 / 2276 | 93 | 105 + 47 | 44 / 25 | 183 |

In I, existing kinase edges with both ends in the network footprint
share an extra weight of 37 or 152 equally. This is one possible
implicit model. It preserves the chosen weight budget without claiming
to reproduce the relaxed peptide.

The primary pair spans 40.82 Å in B. The closest peptide Cα lies
35.90 Å from Leu225 and 11.32 Å from Ser284. We matched on these three
distances before calculating fluctuations. Of 588 eligible ordered
pairs, ten with disjoint endpoints entered the comparison. The
[selection rule](pending_proposals/aurora_a_partner.md#comparators-and-checks)
uses the same ten pairs at both cutoffs. They share the same protein
and are descriptive controls. They do not estimate experimental error.

The [earlier population reporter](aurora_a_tpx2_pilot.md) uses Lys224
and Ser283. At 10 Å, Ser283 contacts TPX2 Lys39 directly (8.37 Å).
The 6.22% decrease for that pair includes a local contact. It cannot
count as a second remote result.

## What can the experiment tell us?

[Ruff et al. (2018), Figure 2b and Methods](https://cdn.elifesciences.org/articles/32766/elife-32766-v2.pdf#page=5)
reported a narrower distribution of fluorescent dye distances with
nucleotide and TPX2 than with nucleotide alone. The authors used
L225C/S284C on a cysteine-modified background and studied phosphorylation
at Thr288. Both deposits have two modified threonines and lack the dyes.
The GNM variable is a scalar internal fluctuation around one structure.
The fitted width also reflects probe motion and the distribution of
conformations. The [earlier forecasts](aurora_a_transfer_validation.md)
used distance centers. Neither quantity can be read as a GNM prediction
of loop populations, catalytic activity or the direction of activation.

We knew the qualitative trend when selecting this comparison.
The experimental evidence cannot resolve whether explicit TPX2 improves
a functional prediction. A test would need a matched construct, nucleotide,
phosphorylation state, reporter model and independent measurement with
uncertainty. This result covers one peptide and one structural pair.
Protein partners and small ligands remain separate questions.

## Checks and reproduction

ElastNetMT supplies all positive modes of the connected unit-spring
GNM and the relaxed reduction. One translation is removed. Relative
fluctuations on all receptor pairs agree between C and the relaxed
receptor in reversed retention order within 10⁻⁹. Renumbering the
residues and atom IDs and relabelling both chains preserved the decisions.
There is one copy of each partner, so no exchangeable biological copies
were available.

Centering matters for a single node. At 7.5 Å, the raw Leu225 diagonal
rises from 0.245105 to 0.249348 in C. On the common receptor reference
it falls to 0.244298. In the synthetic three-node path, attaching one
mobile node at an end raises the other end's raw diagonal from 5/9 to
7/8 while the endpoint relative fluctuation stays at 2. Attaching the
mobile node to both ends lowers that relative fluctuation to 1.
[ElastNetMT control](https://git.uibcdf.org/MolI/allomt/issues/41#issuecomment-16850)

Run the [portable replay](../examples/replay_aurora_a_partner.py) from
the repository root. It uses only Python and the two versioned inputs.

```bash
work=$(mktemp -d)
python -B -S examples/replay_aurora_a_partner.py "$work/report.json"
sha256sum "$work/report.json"
```

The JSON pairs follow the order in `geometry.pairs`. The primary and
pilot come first, then the ten controls. In each panel, `by_weight`
contains the paired differences, fractional decreases and the control
comparison. `mechanical_criterion` is false and
`independent_functional_support` is null. The stored observations
include both raw and receptor-centred values for the two reporters.

To remeasure, use the [recorded provider revisions](validation/aurora_a_partner_execution.json)
and [shared inputs](shared_development_data.md) or local copies with
the same hashes. The [coordinate check](../examples/_aurora_a_partner.py)
requires MolSysMT, PyUnitWizard, BindingMT, ElastNetMT and NumPy.
Expect low-degree warnings for the three small analytic networks.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python -B examples/replay_aurora_a_partner.py "$work/verified.json" \
    --structures /fast_data_2/MolI/allomt/local_data/structures
cmp "$work/report.json" "$work/verified.json"
```

Use new output names. Remove temporary reports after inspection.
The [wwPDB terms](https://www.wwpdb.org/about/usage-policies) apply to
the source coordinates. The receipt preserves the Ackredit references
captured during the provider run.
