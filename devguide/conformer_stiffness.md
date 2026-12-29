# Local stiffness across conformations

A count of positive responses can hide a change of sign in individual
models. In the bound PDZ2 entry, doubling the stiffness at Val9 increased
the Lys38–Lys72 correlation in 28 of 40 models at **each** cutoff. Only
17 models showed an increase at **both**. The effects were small.

[AlloMT #69](https://git.uibcdf.org/MolI/allomt/issues/69) ·
[Replay](../examples/replay_conformer_stiffness.py) ·
[Evidence tables](validation/conformer_stiffness/) ·
[Regression tests](../tests/test_conformer_stiffness.py)

## Test cases

| Case | Question | Material | Principal check |
| --- | --- | --- | --- |
| [Three-node path](#three-node-path) | Can a pair respond without changing communities? | Known spring variances | The adjacent correlation changes sign. |
| [Villin](#villin) | Does the earlier observation persist? | All 20 saved frames | Reclassify the same pair in every frame. |
| [Trp-cage](#trp-cage) | Does the scan handle an NMR ensemble? | Four selected models from 1L2Y | Preserve model numbers and empty outcomes. |
| [PDZ2 reporters](#pdz2-reporters) | Does the sign survive a cutoff change? | 40 models each from 7QCX and 7QCY | Match the two signs within each model. |
| [PDZ2 communities](#pdz2-communities) | Does a join imply a stronger direct correlation? | First model of each entry | Compare the join with the signed change on that geometry. |

## Reproduce the four molecular cases

The [program](../examples/replay_conformer_stiffness.py) checks the input
digests before conversion. Point `ALLOMT_PDZ2_STRUCTURES` to the directory
with the two uncompressed, case-sensitive PDB files. On another machine
use the download links in the table. Follow the
[shared development data policy](shared_development_data.md). The MolSysMT
paths below are relative to [molsysmt/data at 950998d](https://git.uibcdf.org/MolI/molsysmt/src/commit/950998d1e4703c7ba29ae48ba357726a6b30ad0e/molsysmt/data).

| Input | SHA-256 |
| --- | --- |
| [structures/7QCX.pdb](https://files.rcsb.org/download/7QCX.pdb) | `a7761f943ef49070107550d29656eb1193356d84c1eda07884a11fda11ed791e` |
| [structures/7QCY.pdb](https://files.rcsb.org/download/7QCY.pdb) | `0951a939ffe198b2bef51755674dab867d098b6f4fe152bcb52c3c234c0ca794` |
| `h5/traj_chicken_villin_HP35_solvated.h5` | `701372a9749186302717c0c85027e6177bebdeb43a09620f43b930f692898959` |
| `h5msm/1l2y.h5msm` | `6e122c3200031b365c31805c19e3a3e08e8e17452ee2e58ebd6912970408e896` |

Use the tested public operations of [ElastNetMT 0.3.1](https://git.uibcdf.org/MolI/elastnetmt/commit/ef376ef07f1d6bdc6edf22191d323d86a8744622),
MolSysMT, PyUnitWizard and NetworkX 3.7 for the community cases. Ackredit
is needed to write the optional bibliographies. Each command emits CSV
on standard output. Use an empty output directory for new bibliographies.

```bash
export PYTHONPATH="src:examples${PYTHONPATH:+:$PYTHONPATH}"
export ALLOMT_PDZ2_STRUCTURES=/fast_data_2/MolI/allomt/local_data/structures
export ALLOMT_DATA=../molsysmt/molsysmt/data
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
work=$(mktemp -d)
for case in pdz2 pdz2_communities trp_cage villin
do
    root="$ALLOMT_DATA"
    case "$case" in pdz2*) root="$ALLOMT_PDZ2_STRUCTURES" ;; esac
    python -B examples/replay_conformer_stiffness.py "$case" "$root" \
        --bibtex "$work/$case.bib" > "$work/$case.csv" || break
    diff -u "devguide/validation/conformer_stiffness/$case.csv" "$work/$case.csv"
done
python -B -m pytest --receptor=llm tests/test_conformer_stiffness.py tests/test_violin_stiffness.py
```

Inspect differences before discarding the temporary output. The live
PDZ2 regression activates with `ALLOMT_PDZ2_STRUCTURES`. It accepts
2 × 10⁻⁶ Å in distances and 2 × 10⁻⁹ in signed correlations for numeric
rounding. The table checks and analytical cases work without the shared
inputs. The full community replays are explicit commands because of their
cost. See [scientific credit](scientific_credit.md#conformer-cases).

## What is measured

Use one Cα per residue, no periodic imaging, the vectorized scalar
ElastNetMT Gaussian network model (GNM) and all positive modes. At each
cutoff, compare an unperturbed network, a common twofold scaling of every
spring and separate 0.5 and 2 factors on all existing springs touching
one residue. Rebuild contacts for each geometry. Keep them fixed **within**
the perturbation comparison and verify the returned force constants.
A uniform rescaling must preserve the normalized correlations to 10⁻¹⁰.

[Single-residue perturbations](violin_stiffness.md) describe the
intervention and the [original method credit](https://doi.org/10.1371/journal.pbio.1001651).
The community cases additionally compare the unit-contact partitions
and both edge tie orders. Count a join or separation only if the direction
agrees in every setting and tie order **within that sample**. An outside
pair excludes both endpoints of all springs modified for that target
over the supplied panel. Many such pairs can share one residue.

### Fixed reporters in Python

`scan_stiffness_reporters` accepts the same `ViolinNetwork` factories.
Specify target **group indices** and pairs of **reference atom indices**.
The example below reads the first entry. It uses the molecule-wide
numbering of the checked file, independent of matrix positions.
The import from the example directory requires the Python path above.

```python
import os
from pathlib import Path

import allomt
from replay_conformer_stiffness import PDZ, network, read

root = Path(os.environ["ALLOMT_PDZ2_STRUCTURES"])
system, nodes, reference = read(root / "7QCX.pdb", PDZ["7QCX"], 40, 96)
panel = [
    network(system, nodes, cutoff, index=i, sample=f"7QCX model {i + 1}")
    for i in (0, 1)
    for cutoff in ("7 angstrom", "8 angstrom")
]
pair = (nodes[37], nodes[71])
scan = allomt.scan_stiffness_reporters(
    panel,
    reference=reference,
    groups=[reference.atom_groups[nodes[8]]],
    pairs=[pair],
)
soft, stiff = scan.effects
assert len(scan.evaluations) == 16
assert len(stiff.correlations) == 4
assert set(pair) <= set(stiff.outside_atoms)
assert stiff.correlations[0].difference < 0 < stiff.correlations[1].difference
```

`replicate` identifies the sample in the existing panel interface.
Each setting needs one observation per identifier and the same modeled
atoms. The program accepts reordered matrices across cells and aligns the
pair by atom index. Within one cell a changed node order, mismatched
weights, changed contacts, disconnected network or a failed uniform
control invalidates the scan. Reversed duplicates and missing reporter
atoms are errors. Results retain the original reference, settings, sample
labels, provenance, interventions and signed pair values including noncontacts,
zero changes and changes outside selected communities. Each calculation
releases the previous model matrices as the panel advances. A reporter
scan computes no partitions or consensus.

## Three-node path

[Analytical derivation](violin_stiffness.md#reproduce-the-example) ·
[Tests](../tests/test_violin_stiffness.py)

The network has springs 4–1 and 1–6 on a nonsequential reference atom
axis. Quadrupling the first weight changes the adjacent correlation from
−1/√10 to +1/√10 while all nodes remain in the same community. The
noncontact pair 4–6 changes from −4/5 to −5/√34. Scaling both weights
at the middle node leaves both normalized correlations unchanged. Check
that the fixed reporters preserve these values even when no membership
changes would select a pair. The tests also reorder the nodes in the
second sample, reject two disconnected dimers and verify that this
branch does not invoke a graph search or credit NetworkX.

## Villin

[120 intervention rows](validation/conformer_stiffness/villin.csv)

Repeat the [original six interventions](violin_stiffness.md#villin-observations)
at 7 and 8 Å on each of the 20 frames. The selected HDF5 trajectory
contains 36 Cα nodes and spans 100–2,000 ps. The similarly named H5MSM
file contains one structure. Keep the 0-based frame index and the
original groups 6, 18 and 30 (Asp46, Phe58 and Lys70). Inspect Leu42
and Ser43 (atoms 25 and 44), selected after the frame-zero observation.

| Intervention | Joined | Unchanged | Intermittent | Opposed |
| --- | ---: | ---: | ---: | ---: |
| Phe58 × 2 | 1 | 12 | 5 | 2 |
| Lys70 × 0.5 | 1 | 15 | 3 | 1 |

These are counts of frames for that pair. The only unanimous join
in each row occurred in frame zero. The pair stayed outside the
modified contacts in every frame. Intermittent includes a change in
some settings and no change in others. Opposed includes both directions.
The 20 frames come from the same short simulation. Their counts describe
sensitivity to geometry, with no estimate of independent sample size.

## Trp-cage

[16 intervention rows](validation/conformer_stiffness/trp_cage.csv) ·
[1L2Y deposition](https://www.rcsb.org/experimental/1L2Y)

Select models 1, 13, 26 and 38 (indices 0, 12, 25 and 37) from the
38 submitted NMR conformers. These numbers only spread the check
over the stored models. Scale the springs of Gln5 and Gly15 (groups
4 and 14) separately at both cutoffs. Only Gln5 × 0.5 in model 1
gave unanimous changes, two separations outside the modified contacts.
Keep all 15 remaining comparisons in the table. The reporter fields
are blank because this control tests coverage without specifying a
particular pair. No time ordering or functional claim is attached.

## PDZ2 reporters

[320 observations](validation/conformer_stiffness/pdz2.csv) ·
[7QCX](https://www.rcsb.org/structure/7QCX) ·
[7QCY](https://www.rcsb.org/structure/7QCY)

[Ashkinadze et al.](https://doi.org/10.1038/s41467-022-33687-x)
describe the roles of Lys38 and Lys72 in the binding groove. They
report two states per condition with 20 conformers per state. Each
deposition contains 40 models of chain A, residues 1–96 of the domain.
7QCX represents the free protein. 7QCY was determined in the presence
of RA-GEF2 and contains only receptor coordinates. Both networks thus
omit direct peptide springs. The replay verifies chain, residue identity,
sequence and the ordered Cα map. The analysis does not assign state
labels from model serials, assume a time order, or pair serials across
entries. A model counts once per comparison within its entry.

Use Val9 on the first β strand as a fixed perturbation site, motivated
by the region discussed by [Schneider and Antes](https://doi.org/10.1371/journal.pone.0265194).
The direction of this perturbation and the Lys38–Lys72 response are
AlloMT choices. Neither paper establishes a spring factor for Val9.

| Site | Group index | Cα atom index | NZ atom index |
| --- | ---: | ---: | ---: |
| Val9 | 8 | 124 | — |
| Lys38 | 37 | 539 | 546 |
| Lys72 | 71 | 1025 | 1032 |

### Geometry and response

Measure the two distances directly on each stored structure. The Cα
distance ranges are disjoint for these deposits. The side-chain NZ
ranges overlap. An elastic network with one node per residue cannot
resolve the lysine side-chain orientations.

| Entry | Cα–Cα range (Å) | NZ–NZ range (Å) |
| --- | ---: | ---: |
| 7QCX | 10.342–13.507 | 5.476–18.847 |
| 7QCY | 13.814–16.464 | 10.274–24.243 |

The two Cα atoms never contact one another at these cutoffs and
remain outside all modified contacts in each panel. Each row reports
the signed, dimensionless difference ΔC = C(perturbed) − C(unit).
The four columns below classify **models**, comparing ΔC at 7 Å
(first sign) and 8 Å (second sign) at the same spring factor.

| Entry | Factor | +/+ | +/− | −/+ | −/− |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7QCX | 0.5 | 7 | 3 | 14 | 16 |
| 7QCX | 2 | 26 | 9 | 3 | 2 |
| 7QCY | 0.5 | 6 | 14 | 10 | 10 |
| 7QCY | 2 | 17 | 11 | 11 | 1 |

For 7QCY × 2 there are 11 reversals in each direction. All absolute
changes in the full table are below 0.00121. As an exploratory check
after inspecting the signs, require both magnitudes to exceed 0.0001.
Only two of the 22 reversals in that row meet this threshold. The
threshold illustrates sensitivity to counting tiny effects. It has no
biological calibration. Changing the cutoff can change the number
of springs at Val9 and the surrounding contact topology.

## PDZ2 communities

[Four intervention rows](validation/conformer_stiffness/pdz2_communities.csv)

Use model 1 in each entry as a cost and interpretation check at 7 Å.
Recompute both tie orders with the same interventions, comparing unit
contacts and global scaling. Obtain the signed differences below from
the corresponding entries in the full reporter table.

| Entry | Factor | Joined pairs | Separated pairs | Lys38–Lys72 | ΔC |
| --- | ---: | ---: | ---: | --- | ---: |
| 7QCX | 0.5 | 85 | 103 | unchanged | +0.000097387 |
| 7QCX | 2 | 176 | 244 | joined | −0.000093660 |
| 7QCY | 0.5 | 167 | 35 | joined | −0.000003598 |
| 7QCY | 2 | 26 | 0 | unchanged | +0.000067972 |

The signed correlation decreases in both joins. Its baseline is positive
for 7QCX and negative for 7QCY, so even the changes in absolute correlation
differ. Both hierarchies use the full graph. Moving one node can change
many pairs. These two model checks cannot characterize the frequency of a
membership change across the 80 conformers.

## Execution receipt

On 28 December 2026 we ran the four commands serially at low priority
on Ixtlilton with native thread counts set to one. Wall times include
process startup and attribution. They describe these particular inputs
and settings. No GPU or new dynamics were used.

| Case | GNM solves | CSV rows | Wall time (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: |
| Villin | 320 | 120 | 248.76 | 331604 |
| Trp-cage | 48 | 16 | 13.23 | 243600 |
| PDZ2 reporters | 640 | 320 | 46.71 | 498824 |
| PDZ2 communities | 8 | 4 | 109.97 | 504184 |

Each solve serves one spring configuration on one geometry at one
cutoff. Both tie orders reuse its correlations. Repeated edge removal
and shortest-path searches account for the difference in cost between
the two PDZ2 cases. A separate first-model probe took 0.33 s to prepare
four GNMs with their correlation matrices. Its complete community scan,
including those calculations, took 45.26 s.

The source run used Python 3.14.10, NumPy 2.5.5, NetworkX 3.7,
PyUnitWizard 0.29.5+5.g4b68ca4, the MolSysMT and ElastNetMT sources
above and [Ackredit at a95a95b](https://git.uibcdf.org/MolI/ackredit/commit/a95a95beece69748e1d5c5d936a7d4e58a1e786a).
The [issue](https://git.uibcdf.org/MolI/allomt/issues/69) records the
AlloMT commit, exact execution scope and checks. This is a source
replay. It does not qualify an installed distribution.

## Next comparison

The [PDZ2 simulation archive](https://doi.org/10.5061/dryad.3r2280gf2)
is a separate source. A read of the [archive directory and NetCDF headers](https://zenodo.org/records/6363003)
showed four AMBER topologies and four merged trajectories of 18,000 frames
each. The [authors](https://doi.org/10.1371/journal.pone.0265194) describe
separate starts from crystal and NMR structures and exclusion of the
initial 100 ns. Before comparing replicas, verify the actual time axes,
replica boundaries, atom mapping and choice of construct. Preserve
independent starts and use within-replica checks. The replay here uses
none of those simulation frames. Its NMR observations alone establish
neither equilibrium sampling nor a causal biological effect.
