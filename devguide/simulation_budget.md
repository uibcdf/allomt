# Choosing an affordable simulation

**27 December 2026 · [AlloMT #54](https://git.uibcdf.org/MolI/allomt/issues/54).**
Use [analytical controls and saved samples](METHOD_AUDIT.md) first. Keep small
soluble systems on the shortlist. The first CPU check makes a blanket choice
of implicit solvent hard to justify, even for a small protein.

## What is available

On Ixtlilton the shared Python 3.14 environment provided OpenMM 8.6.1,
MDTraj 1.11.2 and MolSysMT. OpenMM listed CUDA but `nvidia-smi` failed
and no NVIDIA device was visible in this session. Plan for CPU until a
device and its allocation are verified. The machine exposed 20 logical
CPUs on a Xeon E5-2630 v4 and 60 GiB RAM. The first observations showed
47 GiB available and 318 GiB free on the shared data volume. These are
snapshots. Other users had work in progress.

The [MolSysMT inputs](https://git.uibcdf.org/MolI/molsysmt/src/commit/145e7d3e897d9f5e010e5c10b468cbcda6c8a39a/molsysmt/data/h5)
are already in Git. Their HDF5 coordinate and time arrays give the following
inventory. The [probe](validation/openmm_cpu_probe.py) pins both SHA-256 values.

| File | Frames × atoms | First to last time | Practical use |
| --- | ---: | --- | --- |
| `traj_pentalanine.h5` | 5,000 × 62 | 10 to 50,000 ps | Periodic dihedral definitions, block sensitivity, frame IDs |
| `traj_chicken_villin_HP35_solvated.h5` | 20 × 4,369 | 100 to 2,000 ps | Solute mapping, water selection, short timing check |

These files alone supply neither a matched allosteric perturbation nor
evidence of equilibrium sampling. Do not treat frame counts as independent
sample sizes. Preserve trajectory provenance before estimating populations.

## Short CPU measurements

For each input use frame zero, Amber14, constrained bonds to hydrogen,
Langevin middle, 300 K, friction 1/ps, 2 fs steps and seed 54. Use
`implicit/obc2.xml` without a cutoff on the protein selection, or the
original solvated frame with TIP3P, periodic box and PME at 1.2 nm.
[OpenMM model options](https://docs.openmm.org/latest/userguide/application/02_running_sims.html)
and the [MolSysMT preparation](https://git.uibcdf.org/MolI/molsysmt/src/commit/145e7d3e897d9f5e010e5c10b468cbcda6c8a39a/molsysmt/data/_make/chicken_villin_HP35.py)
describe the inputs. Each process warmed up for three steps, timed three
blocks of five, and checked finite potential energy after each block.
No trajectories were saved. Repeat in reverse order to check timing
sensitivity. Both passes start from the same frame and seed.

| System and model | Atoms | Seconds per five steps, first pass | Reverse pass | Projected hours per ns |
| --- | ---: | --- | --- | ---: |
| Capped pentalanine, OBC2 | 62 | 0.01014, 0.00646, 0.00652 | 0.00964, 0.00643, 0.00659 | 0.181–0.183 |
| Villin fixture, OBC2 | 605 | 0.59564, 0.59939, 0.59724 | 0.61963, 0.61547, 0.62048 | 16.59–17.21 |
| Villin fixture, TIP3P/PME | 4,369 | 0.29443, 0.28788, 0.29659 | 0.28637, 0.28994, 0.29772 | 8.05–8.18 |

Each projection is the median block time × 100,000 / 3,600. Ranges span
two timings. Only **18 steps per process** ran in these checks. Startup,
equilibration, trajectory I/O, analysis, long-run variability and convergence
are outside the estimate. The explicit case took about half the time here.
This compares two configurations, including the algorithms used for each.
Other hardware, solvent implementations, system sizes and cutoffs need
fresh measurements. Timing cannot validate a physical model.

For scale, two conditions × three independent replicas × 1 ns would cost
about **1.1 h** for the peptide, **100–103 h** for the implicit protein and
**48–49 h** for the explicit protein in serial. At 1 ps per saved frame,
6,000 frames of float32 XYZ alone cost about 4.5, 44 and 315 MB respectively
(12 bytes per atom per frame). This hypothetical budget says nothing about
whether 1 ns resolves the chosen event. We have no production allocation.

## Decision before spending more

1. Start with the [five mechanism controls](METHOD_AUDIT.md#five-controls).
   Use stored pentalanine frames to exercise a LandscapeMT handoff once the
   provider build is available. Look for paired, independently sampled data
   with a measured endpoint before generating trajectories.
2. For a missing contrast, choose the smallest construct preserving both sites,
   their coupling, assembly, chemical environment and measured reporter.
   A peptide is useful for sampling checks. It cannot replace a missing
   allosteric pair. Avoid truncating away the interfaces being tested.
3. Consider implicit solvent for an exploratory soluble system if the target
   observable survives a matched explicit or experimental check. For specific
   waters, ion coordination or membrane coupling, retain the relevant
   environment or defer. Test model sensitivity on the population difference
   or fluctuation statistic of interest. Changing solvent can alter basin
   preferences. [Generalized Born review](https://pmc.ncbi.nlm.nih.gov/articles/PMC6645684/)
   and [a loop free-energy comparison](https://pubmed.ncbi.nlm.nih.gov/15481087/)
   motivate this check. Require independent calibration for physical time.
4. Before a production request, define controls, independent starts, statistical
   precision, a maximum cost and a decision that more data could change.
   Benchmark actual setup and output at the intended size. Compare replicas
   and block lengths, basin revisits, weight concentration and sensitivity
   to starting states. If key states are missing or uncertainty still spans
   the decision boundary at the cap, report insufficient evidence. Seek saved
   data or revise the question. [Sampling quality guidance](https://pmc.ncbi.nlm.nih.gov/articles/PMC6286151/)

## Reproduce the timing check

Use the [site policy](https://git.uibcdf.org/MolI/MolI-Infraestructura/src/commit/1abd05f015bb1a6be9a2b837041c2fa8d69b84e8/operations/ixtlilton-local-ci.md)
and [suite guidance](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/77f67433c066895cfd35003777624856ca6762e4/devguide/resource_aware_execution.md).
The short probes ran serially, at low priority, on a single logical CPU
with a 2 GiB address-space cap per process and 20 s wall limit. Maximum
RSS was 178,340 KiB. The CPU platform requested one worker. Linux showed
two threads for implicit and 24 for PME at inspection, all restricted to
CPU 3. Count all threads in future budgets. Memory pressure averaged zero
over ten seconds before and after. Earlier attempts on a busy CPU timed
out, a two-context attempt aborted and a longer protein probe hit the
CPU limit. The cause of the abort remains unresolved. Run one input per
process and keep the shorter blocks. No failed run enters the table.

Use a disposable working directory `$work` and one available CPU `$cpu`.
Check current pressure and reservations first. A larger run requires a
fresh assessment. Keep any reusable outputs under the
[shared data policy](shared_development_data.md).

```bash
revision=145e7d3e897d9f5e010e5c10b468cbcda6c8a39a
pep=traj_pentalanine.h5
protein=traj_chicken_villin_HP35_solvated.h5
for file in "$pep" "$protein"; do
    git -C ../molsysmt show "$revision:molsysmt/data/h5/$file" > "$work/$file"
done
export OPENMM_CPU_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MALLOC_ARENA_MAX=2
time_allomt_frame() {
    /usr/bin/time -v timeout -k 2s 20s nice -n 18 taskset -c "$cpu" \
        prlimit --core=0:0 --cpu=10:12 --as=2147483648:2147483648 -- \
        python -B -u devguide/validation/openmm_cpu_probe.py "$@"
}
time_allomt_frame "$work/$pep"
time_allomt_frame "$work/$protein"
time_allomt_frame "$work/$protein" --explicit
```

Repeat the last three commands in reverse order. Retire the temporary
copies after use.
