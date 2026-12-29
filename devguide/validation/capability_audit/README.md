# Reproducing the 29 December 2026 audit

[Findings and priorities](../../CAPABILITY_AUDIT.md) ·
[Source under review](https://git.uibcdf.org/MolI/allomt/src/commit/bdb29a7c3f4799eec0c386b47260c8b8711de296) ·
[Issue #76](https://git.uibcdf.org/MolI/allomt/issues/76)

## Scope of the inventory

[operations.csv](operations.csv) records every function exported through
`allomt.__all__` in the reviewed source. The first two line numbers refer to
the start of the unwrapped definition and the entry in
[CAPABILITIES.md](../../CAPABILITIES.md) **at that revision**. The latter
includes the separate credit section. `body_hit` means coverage.py recorded
at least one line inside the function in the selected test process.
Calls through other functions and tests of invalid inputs count.

[inventory.py](inventory.py) also parses the 101 Python files directly in
`examples/`. Its final column lists files with a syntactic call through
`import allomt` or `from allomt import ...`, including aliases. An empty cell
does not exclude indirect use. A call in a script says nothing about
execution, branch selection or biological accuracy. Of 83 files whose
names do not start with an underscore, all are named in the root README or
developer guide and 77 are named in the [cookbook](../../COOKBOOK.md).
The six others are PDZ2 steps documented in the individual case guides.

## Focused tests

Linux x86-64, shared `MolI_dev@3.14`, CPython 3.14.10, pytest 9.2.0,
PytestReceptor 1.2.2, coverage.py 7.17.3, NetworkX 3.7, Ackredit
`0.12.2+6.g7b4814d`, MolSysMT `0.23.0+1045.gbe9aadc06`, PyUnitWizard
`0.29.5+5.g4b68ca4` and ElastNetMT 0.3.1. The published receptor was made
available on the import path for the local run. The bootstrap fixtures
pin 1.1.0. This run supplies local source evidence only.

The selection includes the public operations, controls, method credit,
report validation and four site-recovery modules. It covers **66 of 91**
test modules. The [manifest](tests.txt) separates four provider cases for
timing. Use the recorded [pentalanine](../../cards.md),
[villin](../../violin_communities.md) and
[7QCX and 7QCY](../../conformer_stiffness.md) inputs. These four SHA-256
digests matched before execution. See the [data locations](../../shared_development_data.md).

From the checkout containing this audit, use a clean export of the older
revision. The tests below use the shared development tools with the receptor
already importable. Point the three data variables to the verified files on
other hosts. The timing limits shown are for this local check.

```bash
set -eo pipefail
audit="$PWD/devguide/validation/capability_audit"
work=$(mktemp -d)
mkdir "$work/source"
git archive bdb29a7c3f4799eec0c386b47260c8b8711de296 | tar -xf - -C "$work/source"
export ALLOMT_PENTALANINE_H5="$PWD/../molsysmt/molsysmt/data/h5/traj_pentalanine.h5"
export ALLOMT_VILLIN_H5="$PWD/../molsysmt/molsysmt/data/h5/traj_chicken_villin_HP35_solvated.h5"
export ALLOMT_PDZ2_STRUCTURES=/fast_data_2/MolI/allomt/local_data/structures
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$work" XDG_CACHE_HOME="$work/cache" NUMBA_CACHE_DIR="$work/numba"
export MPLCONFIGDIR="$work/matplotlib" MALLOC_ARENA_MAX=2
export COVERAGE_FILE="$work/coverage" PYTHONDONTWRITEBYTECODE=1
cd "$work/source"
export PYTHONPATH="$PWD/src:$PWD/examples${PYTHONPATH:+:$PYTHONPATH}"
timeout -k 5s 105s nice -n 17 prlimit --core=0:0 --as=4294967296:4294967296 \
    --cpu=96:99 -- python -B -m coverage run --source=src/allomt -m pytest \
    --receptor=llm -p no:cacheprovider @"$audit/tests.txt"
python -B -m coverage json -o "$work/report.json"
python -B -S "$audit/inventory.py" "$work/report.json" > "$work/operations.csv"
cmp "$audit/operations.csv" "$work/operations.csv"

mapfile -t provider_cases < <(sed -n 's/^--deselect=//p' "$audit/tests.txt")
timeout -k 5s 100s nice -n 17 prlimit --core=0:0 --as=4294967296:4294967296 \
    --cpu=91:94 -- python -B -m pytest --receptor=llm -p no:cacheprovider \
    "${provider_cases[@]}"
```

| Source check | Outcome | Wall time including startup | Peak resident memory |
| --- | --- | ---: | ---: |
| Instrumented selection including pentalanine | 750 passed, four separately selected | 21.79 s | 367,956 KiB |
| Three villin tests and one PDZ2 test, without coverage | Four passed | 70.81 s | 556,280 KiB |

The two selections are disjoint. The instrumented process reached 6,355
of 6,685 executable statements in `src/allomt` (95.06%). The statement
count excludes the second run, scripts and subprocesses. No full suite,
new simulation, wheel build, independent prospective trial or other
Python version was part of this audit.

## Replays and adverse controls

From the same export the following source checks gave the outcomes below.

```bash
python -B examples/compare_mechanism_controls.py
python -B examples/check_communication_routes.py
python -B examples/replay_m4_thermodynamic_coupling.py "$work/m4.json"
python -B examples/replay_aurora_a_thermodynamic_coupling.py "$work/aurora_a.json"
(cd "$ALLOMT_PDZ2_STRUCTURES/.." && sha256sum --check structures/occupied-site-routes.SHA256SUMS)
python -B examples/replay_ensemble_site_relay_panel.py \
    --structures "$ALLOMT_PDZ2_STRUCTURES" --output "$work/abl.json"
cmp "$work/abl.json" "$ALLOMT_PDZ2_STRUCTURES/../replays/ensemble-site-relay-panel/ab836c0/report.json"
```

- [Mechanism controls](../../ensemble_linkage.md) reproduced M, P, F, K and N.
  A separate `--landscapemt` run with the neighboring source at `3807806`
  on `PYTHONPATH` stopped during import of `_rust`. The shared environment
  had no installed LandscapeMT and the checkout had no built extension.
  No basin estimator executed.
- The [four-node check](../../communication_routes.md) exchanged the leading
  intermediates and kept marginal contacts at 0.5 with family support
  1 or 0. All six pinned Abl structures matched. The [Abl report](../ensemble_site_relay_panel_execution.json)
  matched byte for byte, SHA-256
  `bf29769d7a469919cc0e7f29b9705e3e2df6bb3408288ba423a69b6010df69ab`.
- [M4 and Aurora A](../../thermodynamic_coupling.md) reproduced the reported
  scientific outcomes. M4 gave −14.78 and −10.62 kJ/mol with reciprocal
  paths missing. The Aurora A residual was +1.10 kJ/mol with bounds
  [−1.66, +4.61], leaving closure unresolved. The new JSON reports have
  different digests from the original installed-wheel receipts.
- For the PDZ2 boundary check in [#77](https://git.uibcdf.org/MolI/allomt/issues/77),
  count values satisfying `abs(float(v) - 0.75) <= 2 * math.ulp(0.75)` in
  every column containing `occupancy` in the [motion](../pdz2_motion/edges.csv)
  and [holdout](../pdz2_holdout/edges.csv) CSVs. The counts are 0/642 and
  0/6,512. Neither file retains every discarded pair.
- Each [archived defect report](../../archive/README.md) provides its own
  minimal command, observed output, controls and intended regression.
  These checks expose behaviors outside the passing selection.

Inspect the output, leave the temporary export and retire only the scratch
tree created for this run. The inventory, manifest, checks and original
case receipts are the durable evidence.
