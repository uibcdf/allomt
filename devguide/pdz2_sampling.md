# PDZ2 sampling in the Schneider trajectories

**The Cα distance changes in opposite directions in two sources.**
The Lys38–Lys72 distance increases by 3.254 Å between the means of the
two NMR deposits in [#69](conformer_stiffness.md#pdz2-reporters). In
the archived simulations the peptide condition has a shorter mean
distance by 0.209 Å for crystal starts and 0.294 Å for NMR starts.
An NMR starting model and a set of deposited NMR conformers answer
different sampling questions. Neither supplies equilibrium weights here.

[AlloMT #70](https://git.uibcdf.org/MolI/allomt/issues/70) ·
[Program](../examples/replay_pdz2_sampling.py) ·
[Trajectory reader](../examples/_pdz2_trajectory.py) ·
[Tests](../tests/test_pdz2_sampling.py) ·
[Runs](validation/pdz2_sampling/runs.csv) ·
[Contrasts](validation/pdz2_sampling/contrasts.csv)

## Test cases

| Question | Input or control | Expected observation |
| --- | --- | --- |
| Can the runs be separated? | Four merged time axes, plus clocks with gaps, duplicate points, shifted phase, extra or missing resets and wrong units | Nine resets and ten complete clocks per file. Reject every damaged control. |
| Are the reporters comparable? | 7QCX and four topologies. Change a residue, remove a Cα or duplicate a lysine NZ. | Resolve the same 96 residues. Exclude the peptide. Reject each altered map. |
| Can direct distances cross a periodic break? | Check all backbone steps and both lysine spans. Insert implausible spans, missing data or a duplicate run. | Retain all 40 deposited runs. Stop on the damaged controls. |
| Does the contrast depend on the window? | Compare the first and last 900 frames within each run. | The NZ contrast for crystal starts changes sign. |
| Does an arbitrary pairing matter? | Give both arms nine means of 10 Å and one of 19 Å at the same ordinal. | Independent omissions give nine positive, nine negative and 82 zero contrasts. Matching ordinals would hide all variation. |
| Can the NMR and simulation workflows share credit? | Register both sets of sources in one Ackredit session. | Ten distinct records from 14 uses. Cite the shared software and 7QCX once each. |

## Inputs and run boundaries

[Schneider's dataset](https://doi.org/10.5061/dryad.3r2280gf2) contains
the free human hPTP1E PDZ2 domain and its complex with RA-GEF-2.
[Schneider and Antes](https://doi.org/10.1371/journal.pone.0265194)
describe ten 1 μs simulations per system with separate heating and seeds.
They excluded the initial 100 ns. The simulations used explicit solvent.
These files contain the solute coordinates. We applied no second discard.

| Start | Free system | With peptide | Starting structures, free / complex |
| --- | --- | --- | --- |
| Crystal | `pdz2-apo` | `pdz2-pep` | 3LNX / 3LNY |
| NMR | `pdz2-apo-NMR` | `pdz2-pep-NMR` | 3PDZ / 1D5G |

Within `md-trajectories/trajectories/<system>/` use the matching
`<system>.prmtop` and `<system>.merged.prod.100-1000ns.nc`.
Check the NetCDF time and coordinate axes, units and topology size.
In all four files the time falls from 1,000,010 to 100,510 ps before
zero-based frames 1800, 3600, 5400, 7200, 9000, 10800, 12600, 14400 and
16200. Detect those drops before checking run lengths. Each trace has
1,800 points spaced by 500 ps, spanning 899.5 ns from first to last point.
All 72,000 frames passed. Every run has a distinct byte sequence for the
selected coordinates. A reset establishes a boundary. The simulation
protocol supplies the evidence about separate starts. These checks cannot
prove independence or identify matched seeds between conditions.

### Identity and distance checks

Use [7QCX](https://doi.org/10.2210/pdb7QCX/pdb) only for the sequence
and residue map. [Ashkinadze et al.](https://doi.org/10.1038/s41467-022-33687-x)
motivate inspecting the two lysines. The AMBER topologies have 1,422
atoms without peptide and 1,629 with peptide. MolSysMT assigns a single
chain ID to all groups in each topology. Check residues 1–96 against
7QCX and, only in the peptide systems, require the appended 15 residues
`FADSEADENEQVSAV`. Do not use chain ID to select the receptor.

| Zero-based atom indices | Lys38 Cα | Lys38 NZ | Lys72 Cα | Lys72 NZ |
| --- | ---: | ---: | ---: | ---: |
| 7QCX | 539 | 546 | 1025 | 1032 |
| All four AMBER topologies | 542 | 556 | 1028 | 1042 |

MolSysMT resolves each map and measures distances in pairs on the
stored coordinates. Use PyUnitWizard to express them in Å. Check the
95 adjacent Cα distances per frame against a broad 2.5–5.0 Å range
and each lysine Cα–NZ span against 7.5 Å before using direct distances
without periodic imaging. The observed extrema were 3.552–4.161 Å for
backbone steps and 6.689 Å for the longest lysine span. These checks
target gross breaks in the selected coordinates. They cannot establish
continued peptide binding, correct imaging of another molecule or
full stereochemical quality.

## Results by starting structure

The [run table](validation/pdz2_sampling/runs.csv) has one row per
system, run and reporter. Run numbers start at one within each file.
Frame indices start at zero and include both endpoints. Distance columns
use Å. Each row retains extrema and six consecutive means of 300 frames.
The first three blocks form the first half. The other three form the
second. No block crosses a reset. The six blocks describe time variation
within one run. Treating the blocks as independent would overstate the
amount of evidence.

For each starting family calculate **Δ = peptide mean − free mean**.
Weight the ten runs equally in each condition. Repeat within each half.
Then omit one whole run per condition in all 10 × 10 combinations,
averaging the remaining nine per condition. The resulting range measures
sensitivity to omissions. It has no confidence level or probability
interpretation. The [contrasts](validation/pdz2_sampling/contrasts.csv)
use the six-decimal block table.

| Start | Pair | Free | Peptide | Δ | Δ first half | Δ second half | Δ range after omissions |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Crystal | Cα | 14.263 | 14.055 | −0.209 | −0.288 | −0.130 | −0.293 to −0.103 |
| NMR | Cα | 14.494 | 14.200 | −0.294 | −0.356 | −0.233 | −0.537 to −0.060 |
| Crystal | NZ | 16.642 | 16.857 | +0.215 | −0.065 | +0.494 | −0.082 to +0.469 |
| NMR | NZ | 16.708 | 17.278 | +0.570 | +0.524 | +0.616 | +0.289 to +1.043 |

### Variation within and between runs

The Cα contrasts stay negative under these tests. Individual run means
overlap between conditions in every row. The largest within-run change
can exceed the entire contrast.

| System | Cα run means (Å) | Largest absolute half change (Å) | NZ run means (Å) | Largest absolute half change (Å) |
| --- | ---: | ---: | ---: | ---: |
| `pdz2-apo` | 14.194–14.342 | 0.151 | 16.502–16.912 | 0.613 |
| `pdz2-pep` | 13.183–14.746 | 0.949 | 14.838–19.384 | 3.000 |
| `pdz2-apo-NMR` | 13.931–15.207 | 0.739 | 15.716–17.856 | 1.608 |
| `pdz2-pep-NMR` | 12.800–15.823 | 1.161 | 14.175–18.816 | 1.609 |

All ten negative NZ contrasts for crystal starts omit **run 2 of
`pdz2-pep`**. Its half means are 17.884 and 20.884 Å. Omitting only
this peptide run and keeping all ten free runs gives Δ = −0.066 Å.
The run passes the input checks and remains in the primary result.
This observation was made after inspecting the contrasts.

For the NMR comparison use [the earlier table](validation/conformer_stiffness/pdz2.csv)
at one setting (7 Å, factor 0.5) to count each of the 40 models per entry
once. Geometry is identical across repeated settings. The free and
peptide-condition Cα means are 11.952 and 15.206 Å. Their difference
is descriptive. The deposited structures are neither a time series
nor the starting models of the simulations.

## Reproduce

From the repository root, recalculate the four contrasts using only
Python and the committed run table.

```bash
python -B -S examples/replay_pdz2_sampling.py summarize \
    devguide/validation/pdz2_sampling/runs.csv
```

To inspect the influential run in Python, set `PYTHONPATH=examples`
and use the same six blocks.

```python
import csv
from statistics import fmean
from replay_pdz2_sampling import read_blocks

with open("devguide/validation/pdz2_sampling/runs.csv", newline="") as stream:
    blocks = read_blocks(csv.DictReader(stream))
run = blocks["pdz2-pep", "NZ", 2]
print(round(fmean(run[:3]), 3), round(fmean(run[3:]), 3))  # 17.884 20.884
```

### Full trajectory replay

Use the [shared data root](shared_development_data.md) or download these
two inputs under the same relative paths. Preserve the original ZIP.

| Relative path and source | SHA-256 |
| --- | --- |
| [trajectories/pdz2-dryad-3r2280gf2/md-trajectories.zip](https://zenodo.org/records/6363003/files/md-trajectories.zip) | `b6f9f271e950047c80b27658849bec5904d46cdb911cecd5146b1666b8c79c19` |
| [structures/7QCX.pdb](https://files.rcsb.org/download/7QCX.pdb) | `a7761f943ef49070107550d29656eb1193356d84c1eda07884a11fda11ed791e` |

The ZIP has 1,224,052,001 bytes. Its MD5 matches
`305c567bed3d70d51de552ad351c9984` on the [Zenodo mirror](https://zenodo.org/records/6363003).
The replay verifies both SHA-256 values before conversion. It uses
temporary space for one uncompressed NetCDF file at a time. Allow at
least 354 MB for the extracted pair. Keep the output directory separate
from the shared inputs.

```bash
export PYTHONPATH="src:examples${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
root=/fast_data_2/MolI/allomt/local_data
export ALLOMT_PDZ2_MD="$root/trajectories/pdz2-dryad-3r2280gf2"
export ALLOMT_PDZ2_STRUCTURES="$root/structures"
work=$(mktemp -d)
python -B examples/replay_pdz2_sampling.py measure \
    "$ALLOMT_PDZ2_MD" "$ALLOMT_PDZ2_STRUCTURES" \
    --bibtex "$work/sampling.bib" > "$work/runs.csv"
python -B -S examples/replay_pdz2_sampling.py summarize \
    "$work/runs.csv" > "$work/contrasts.csv"
diff -u devguide/validation/pdz2_sampling/runs.csv "$work/runs.csv"
diff -u devguide/validation/pdz2_sampling/contrasts.csv "$work/contrasts.csv"
python -B -m pytest --receptor=llm tests/test_pdz2_sampling.py
```

Review differences and retire the temporary directory. Both environment
variables activate the live test, which allows 2 × 10⁻⁶ Å for rounding.
The saved-table tests need neither input. The joint source-registration
test also needs the [conformer example dependencies](conformer_stiffness.md#reproduce-the-four-molecular-cases).

### Execution receipt

On 28 December 2026 on Ixtlilton the measurement command with
[Ackredit](scientific_credit.md#pdz2-trajectories) took 29.85 s and
410,084 KiB peak RSS on a single CPU thread. We used Python 3.14.10,
NumPy 2.5.5, netCDF4 1.7.5, OpenMM 8.6.1,
[MolSysMT at 950998d](https://git.uibcdf.org/MolI/molsysmt/commit/950998d1e4703c7ba29ae48ba357726a6b30ad0e),
[PyUnitWizard at 9f01f88](https://git.uibcdf.org/MolI/pyunitwizard/commit/9f01f88c18609ff9db44472817df9a706e6b97b5)
and [Ackredit at a95a95b](https://git.uibcdf.org/MolI/ackredit/commit/a95a95beece69748e1d5c5d936a7d4e58a1e786a).
The timed replay used a clean source export of PyUnitWizard because
the shared checkout changed during validation. Both CSV files and the
bibliography matched byte for byte. Editable version strings can reflect
earlier builds. No GPU or new dynamics were required.

## Decision for method comparisons

Use these data to test how a method responds to the choice of reporter,
starting structure and run. Keep all four systems separate. For a first
mechanical comparison, fix the Val9 intervention and both cutoffs from
[#69](conformer_stiffness.md#pdz2-reporters) before selecting frames.
Compare within-run variation and between-run disagreement with a contact
control. Specify how the peptide enters the model. A receptor-only
calculation can miss direct peptide contacts. A distance change in the
binding groove alone establishes no remote causal mechanism.

The [motion comparison](pdz2_motion.md) applies those choices to all
40 runs. It reports signed displacements, a two-snapshot mechanical
comparison per run and community changes on shared receptor contacts.

The [LandscapeMT source](https://git.uibcdf.org/MolI/landscapemt/commit/3807806f00b53fb2769acdbf1f404b8888c08d15)
could not import its native `_rust` extension here. The public
autocorrelation operation could not run. Keep the run boundaries
when checking it in a built environment. [LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7)
tracks equilibrium diagnostics. Mean shifts, run spread and omissions
cannot establish stationarity, effective sample size, state populations,
kinetics, affinity or equilibrium. The NMR discrepancy therefore remains
open.
