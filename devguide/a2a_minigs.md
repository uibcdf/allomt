# Does mini-Gs selectively restrict motion at the A2A agonist site?

**NECA bound more tightly in the presence of mini-Gs.** In both copies
of the crystal complex, the two binding sites are far apart. The
mechanical model gave a small decrease in the variance of the distance
between Thr88 and Asn253. The median decrease at ten matched pairs was
larger in every comparison. This calibration failed the test for a
selective mechanical response at the agonist site.

[AlloMT #45](https://git.uibcdf.org/MolI/allomt/issues/45) ·
[Criteria fixed before scoring](https://git.uibcdf.org/MolI/allomt/src/commit/34f7150264d674ad9d28957e25fefe39d538823f/devguide/pending_proposals/a2a_minigs.md) ·
[Protocol](validation/a2a_minigs_protocol.json) ·
[Observations](validation/a2a_minigs_observations.json) ·
[Execution receipt](validation/a2a_minigs_execution.json)

## What did the experiment measure?

[Carpenter et al., Figure 1b and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4979997/)
measured competition between the agonist NECA and radiolabelled ZM241385
in HEK293-F membranes expressing wild-type human A2A. At 100 mM NaCl,
the reported apparent Ki was 4.6 ± 0.3 µM without added mini-Gs and
430 ± 80 nM with 25 µM mini-Gs. The figure reports three experiments
in duplicate. We used only these two conditions.

The ratio of the two estimates is **10.70**. Moving the printed values
to opposite ends of their reported errors gives ratios from 8.43 to
14.00. This is a sensitivity check with no assigned confidence level.
The assay supports an effect on affinity. It cannot resolve the sign or
magnitude of a change in a particular Cα distance variance. We knew the
assay result when choosing this case.

## Are the surfaces separate?

[2YDV](https://www.rcsb.org/structure/2YDV) contains a
[thermostabilised receptor](https://doi.org/10.1038/nature10136) with
NECA and no mini-Gs. [5G53](https://www.rcsb.org/structure/5G53)
contains two copies of the complex at 3.4 Å resolution. In these tables
the chain letters are mmCIF label IDs. Positions are author residue
numbers. Each NECA is NEC 400 with 22 heavy atoms.

| Entry | Receptor | NECA | Mini-Gs | Observed Cα counts, receptor / mini-Gs | Closest NECA to mini-Gs |
| --- | --- | --- | --- | ---: | ---: |
| 2YDV | A | B | absent | 298 / 0 | — |
| 5G53 | A | E | C | 279 / 196 | 25.306 Å |
| 5G53 | B | H | D | 284 / 185 | 25.627 Å |

We counted contacted receptor residues on the observed heavy atoms
before restricting the mechanical model to common positions. At all
three thresholds, there were zero direct NECA to mini-Gs contacts and
zero receptor residues shared between their footprints. The assay
therefore qualifies as spatially separate on these coordinates.
The [MBP comparison](mbp_maltose.md) illustrates the shared-residue
check with an overlapping antibody epitope.

| Cutoff | A/C, NECA / mini-Gs | B/D, NECA / mini-Gs |
| --- | ---: | ---: |
| 4 Å | 16 / 23 | 16 / 21 |
| 4.5 Å | 18 / 24 | 18 / 22 |
| 5 Å | 21 / 27 | 21 / 26 |

Residues 208, 210 and 211 contact mini-Gs in A/C and lack coordinates
in receptor B. A check limited to common positions would lose these
observations. Missing residues and incomplete side chains limit the
claim to the deposited atoms. We excluded tags, additives, solvent
and GDP, which is resolved only in chain C. We did not reconstruct
the membrane, missing segments or side chains.

## What does a mobile protein add?

Use receptor Cα positions 6–146, 159–207 and 224–305 in all states.
These 272 positions include four substitutions in 2YDV relative to
5G53, L48A, A54L, T65A and Q89A. Position 89 neighbours the primary
reporter and contacts NECA. Differences between crystals combine
construct, packing, resolution and conformational effects. The two
5G53 copies share a diffraction experiment.

Thr88 and Asn253 contact NECA on helices 3 and 6. Their Cα distance
is 16.486 Å in 2YDV and 16.176 and 16.181 Å in 5G53. Asn253 and
His278 on helices 6 and 7 give a secondary distance of 15.976 Å
in 2YDV and 15.919 and 15.942 Å in 5G53. These are distances in
static structures. Variance in each network is a separate quantity.

The [shared comparison code](../examples/_partner_mechanics.py)
uses MolSysMT for molecular distances, BindingMT for contacts and
ElastNetMT for anisotropic network models. The primary comparison
uses a single mobile Cα per observed protein residue on the chosen
axes. NECA defines the reporter site. We tested its mechanical
contribution separately.

| Model | Receptor coordinates | Added interactions |
| --- | --- | --- |
| A | 2YDV | None |
| B | 5G53 | None |
| I | Same as B | Distribute one unit per receptor–mini-Gs edge over existing receptor edges with both ends in the network footprint. |
| C | Same as B | Add the observed mobile mini-Gs Cα nodes and their internal and cross edges. |

For each receptor pair let V be the variance projected along the
reference separation in the corresponding model. Use all positive
modes, six rigid motions removed and unit springs. Report geometry
as 100 × (V_B / V_A − 1). For I and C the decrease in percent is
100 × (1 − V_model / V_B). A positive decrease alone is expected
when adding constraints.

Match each pair jointly in both 5G53 copies on Cα separation and
the distance of each endpoint to its nearest mini-Gs Cα. Exclude
either binding site at 5 Å in any structure, positions within four
sequence steps of any anchor and residues within 14 Å of a mini-Gs
Cα in either copy. Keep candidates within 5 Å on each descriptor.
Rank by summed squared errors across both copies, breaking ties by
residue numbers. We obtained 670 and 661 eligible ordered pairs and
kept ten per reporter without endpoint reuse within each panel.

At unit interface weight, the primary decrease must exceed zero,
the matched median and the I decrease for **both** copies at **both**
cutoffs. Direct contacts or overlap withhold the decision. The
numerical tolerance is 10⁻⁸ on fractional changes.

| Thr88–Asn253 | Cutoff | Geometry (%) | I decrease (%) | C decrease (%) | Matched median for C (%) | Controls exceeded |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A/C | 12 Å | −0.2435 | 0.01331 | 0.04084 | 0.14544 | 2/10 |
| B/D | 12 Å | +0.1990 | 0.01025 | 0.04061 | 0.14206 | 2/10 |
| A/C | 14 Å | +0.1387 | 0.00293 | 0.00120 | 0.05853 | 0/10 |
| B/D | 14 Å | +0.5914 | 0.00306 | 0.00116 | 0.05604 | 0/10 |

At 12 Å, C reduced the primary variance more than I. At 14 Å, I
reduced it more. The median comparison failed in both cases.
The two copies even differ in the sign of the 12 Å geometry change.

Adding 22 mobile NECA atoms to **every** state reduced the primary
C effect to 0.00429–0.00454% at 12 Å and 0.00033–0.00040% at 14 Å.
Restricting mini-Gs instead to its 181 common Cα positions retained
the negative result. The secondary pair and half and double cross
weights also fell below their respective medians. The 40 comparisons
share structures, pairs and models. They provide sensitivity checks
without increasing the experimental sample size.

The data support a remote effect on agonist affinity. The tested
distance variances do not explain it. The [next test under #41](pending_proposals/aurora_a_partner.md)
needs an independent observable on the scale predicted by the model.

## Reproduce the comparison

The [offline replay](../examples/replay_a2a_minigs.py) requires only
the Python standard library. Run from the repository root and use a
new output path each time.

```bash
work=$(mktemp -d)
python -B -S examples/replay_a2a_minigs.py "$work/report.json"
```

Use the providers in the receipt and both original mmCIF files
from the [shared data directory](shared_development_data.md) for
the [coordinate check](../examples/_a2a_minigs.py).

```bash
structures=/fast_data_2/MolI/allomt/local_data/structures
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
    python -B examples/replay_a2a_minigs.py "$work/checked.json" --structures "$structures"
cmp "$work/report.json" "$work/checked.json"
```

The coordinate check verifies file hashes, maps, receptor edges,
spring weights and both projections under balanced forces with reversed
receiver order. It compares measurements to the frozen observations
before scoring the same records as the offline command. Each variance
vector begins with both reporters, followed by ten controls for each
in the order stored in `matched`. In the contact records R is receptor,
L is NECA and G is mini-Gs. RL and RG list contacted receptor residues.
LG counts direct atom pairs. The [tests](../tests/test_a2a_minigs.py)
exercise reordering, direct contacts, shared positions, synthetic
selectivity, ties and incomplete inputs.
