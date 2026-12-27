# Can SthK test a remote response to cAMP?

**No forecast for this pair under the current model.** In each of
eight cAMP structures, the network joins the Cα of Ser361 directly to
the nucleotide. The minimum distances for the 30 observed copies
range from 10.37 to 11.16 Å. Both 12 and 14 Å networks include that edge.
This is a limitation of the proposed remote test. It leaves the
biological mechanism and the direction of the measured change open.

The [study](https://git.uibcdf.org/MolI/allomt/issues/49) follows the
[MBP comparison](mbp_probe.md). We inspected candidate coordinates
before recording the [panel](validation/sthk_protocol.json). We kept
experimental response values and the direction of change masked.
The [replay](../examples/screen_sthk.py) reads structural evidence only.

## What the experiment measures

[Eggan et al. (2025)](https://doi.org/10.7554/eLife.106892) used
S361Acd and V416C with a ruthenium acceptor. They analysed both
intrasubunit and intersubunit distances in a C-terminal fragment
(Figure 4) and the full channel (Figure 6). The full construct uses
a cysteine-free background and detergent. A wild-type channel in a
nanodisc is an imperfect structural proxy for that experiment.

The [methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12342821/#s4-6)
also link the fits. In the homotetramer fits the authors fixed the
intersubunit distribution centres and widths from a prior fit.
Counting these widths again as independent full-channel observations
would duplicate evidence. For any new comparison, distinguish a
component width from the width of a mixture whose occupancies vary
with dose. The existence of a supplementary workbook alone cannot
establish a separately measured width at each dose.

## What the structures allow

Use the native positions as anchors. For a reporter to qualify,
both ends must avoid observed heavy-atom contacts within 4.5 Å and
direct springs from their Cα to any ligand heavy atom at each cutoff.
These two checks give different answers here. The closest observed
reporter heavy atom to cAMP is 7.66 Å away, yet Ser361 acquires
two to five springs at 12 Å and twelve to fourteen at 14 Å.

The table gives the shortest Cα to cAMP heavy-atom distance per
deposited copy, in Å. Ranges span copies. The extra structures check
sensitivity to preparation and conformation. Copies share structural
information and supply no additional experimental replicates.

| cAMP entry | Preparation | Copies | Ser361 | Val416 |
| --- | --- | ---: | ---: | ---: |
| [6CJU](https://www.rcsb.org/structure/6CJU) | Full channel | 4 | 11.16 | Missing |
| [9NWK](https://www.rcsb.org/structure/9NWK) | Full channel, DOPC and POPE | 4 | 10.37 | Missing |
| [7RSH](https://www.rcsb.org/structure/7RSH) | Y26F, closed | 4 | 10.93–10.94 | 15.87 |
| [7RTJ](https://www.rcsb.org/structure/7RTJ) | Y26F, activated | 4 | 10.92 | 9.64 |
| [35VC](https://www.rcsb.org/structure/35VC) | DOPC and POPA | 4 | 10.60 | Missing |
| [10RX](https://www.rcsb.org/structure/10RX) | Low temperature | 4 | 10.74 | Missing |
| [8VT9](https://www.rcsb.org/structure/8VT9) | PIP2 also present | 4 | 11.07 | Missing |
| [4D7T](https://www.rcsb.org/structure/4D7T) | C-terminal fragment | 2 | 10.60–10.90 | 9.06–9.22 |

In each full channel we checked all four cAMP molecules (22 heavy
atoms each) against each donor. The nearest one belongs to the
donor's own chain. Moving the
acceptor to any of the three other subunits leaves that connection
intact. This covers all 12 ordered intersubunit assignments per
tetramer without assuming which ones contribute to the measured signal.
This calculation uses the deposited occupancy pattern. It does not
assign a microscopic occupancy to a particular experimental dose.

For 4D7T, chains A and B each seed a separate symmetry assembly
(PDB REMARK 350). Each donor already connects to the nucleotide in
its own subunit. Adding symmetry copies can only maintain or shorten
the minimum distance. Each seed therefore rules out a remote pair
for either assignment. We leave the other subunits unbuilt. A clear
seed alone could never establish clearance of the full assembly.

Val416 is missing from 20 of the 30 cAMP copies. Both unoccupied
references, [6CJQ](https://www.rcsb.org/structure/6CJQ) and
[9NWJ](https://www.rcsb.org/structure/9NWJ), also lack Val416 in all
four chains. The closed Y26F channel already contains cAMP.
[6CJT](https://www.rcsb.org/structure/6CJT) and
[4D7S](https://www.rcsb.org/structure/4D7S) contain cGMP. None
provides a complete ligand-free reference for this pair.

## Backup and controls

For [adenylate kinase positions 142 and 203](https://pmc.ncbi.nlm.nih.gov/articles/PMC3123985/),
both anchors occur in [4AKE](https://www.rcsb.org/structure/4AKE).
In [1AKE](https://www.rcsb.org/structure/1AKE), Ala203 lies
7.19–7.49 Å from Ap5A in both chains, including both alternatives
in A. The direct edge excludes this structural proxy. The inhibitor
complex alone cannot establish correspondence with the solution assay.

The [MBP controls](validation/mbp_probe_mechanics.json) recover the
previous clearances. In 1ANF the 322–278 pair clears both cutoffs
(17.45 and 24.17 Å). Ser211 in 295–211 makes one direct spring at
12 Å and six at 14 Å. These controls already informed development.

None of the new pairs clears the bound geometry. We stopped before
matching controls, fitting probes or reading results. Changing the
cutoff after screening would define a different study. For the next
protein, look for two observed remote anchors in matched unoccupied
and bound structures and independently estimated widths in each
condition. Keep the outcomes masked until a forecast is committed.

## Reproduction

The portable replay needs Python's standard library and a new output
path. Its [observations](validation/sthk_observations.json) use PDB
author numbering. An unoccupied entry stores the observed heavy-atom
count at each position. Bound entries give the count, minimum Cα
distance, minimum heavy-atom distance, atom contact count and spring
counts in cutoff order. A missing position is zero in the unoccupied
map and `null` in the bound map. In 1AKE, `A.B` denotes chain A with
alternative B.

```bash
work=$(mktemp -d)
python -B -S examples/screen_sthk.py "$work/report.json"
```

To check the original coordinates, use the [shared data](shared_development_data.md)
and provider revisions in the [execution receipt](validation/sthk_execution.json).

```bash
python -B examples/screen_sthk.py "$work/checked.json" \
    --structures /fast_data_2/MolI/allomt/local_data/structures
cmp "$work/report.json" "$work/checked.json"
```

The [coordinate check](../examples/_sthk.py) uses MolSysMT for atom
identities and distances and BindingMT for heavy-atom contacts.
ElastNetMT builds the direct contact matrix on each observed chain's
Cα atoms plus the relevant ligand atoms. A direct edge depends only
on its two coordinates and the cutoff. We check each entry against
the distance calculation. No mode or response is calculated on these
subsets. The [tests](../tests/test_sthk.py) cover missing positions,
partial assemblies, both cutoffs, the MBP controls and unit checks.
