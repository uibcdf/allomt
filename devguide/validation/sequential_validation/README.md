# R17 execution receipt

Owner: [MolI/allomt#94](https://git.uibcdf.org/MolI/allomt/issues/94).
The [scientific protocol](../../sequential_validation.md) distinguishes eight
implemented themes from missing molecular validation and two operational gates.

- [Inputs and final changed Python hashes](source-inputs.json): original GRB2
  measurements/seed, LacI dates, molecular structures, pentalanine and the
  newly received original HCN4 supplement. No fitted MoCHI energies are used.
- [Outcomes](outcomes.json): compact executed results, including unavailable
  PFK mechanics and the unchanged LandscapeMT import failure.
- [Environment](environment.json): CPython 3.14.10 in `MolI_dev@3.14`, package
  metadata and closeout provider source inventory. Installed AlloMT version
  metadata predates the checkout; it is not the tested source identity.
- [Artifact manifest](artifacts.json): 21 retained files, 45,044,121 bytes,
  under the [shared-data policy](../../shared_development_data.md). Directories
  use mode 2770, files 0660 and group `moli-users`. Owner: AlloMT maintainers.
  Review at provider receiving, the next replay or resolution of #94; retain
  input provenance while these cases remain maintained.

## Executed checks

The focused scientific command passed **169 tests**, including actual Ackredit
sessions, reused references, isolated criterion credits, analytical controls,
GRB2/LacI existing replay guards, HCN4 fourth-response exclusion and saved
pentalanine geometry against the independent reader. Reporting passed one test.
Ruff check, Ruff format check and the development-guide index check passed.
A `python -S` execution of the new analytical control example passed without
site packages or Ackredit. The complete suite and native builds were not run;
no operator-approved heavy-work turn was allocated. No new simulation ran.

The scientific selection was:

```bash
python -m pytest --receptor=llm \
  tests/test_sequential_validation.py tests/test_mechanism_planning.py \
  tests/test_functional_mutation.py tests/test_site_coevolution.py \
  tests/test_cards.py tests/test_cards_sampling.py tests/test_ensemble_linkage.py \
  tests/test_assembly_function.py tests/test_method_credit.py \
  tests/test_predictive_planning_cases.py
python -m pytest --receptor=llm tests/test_reporting_protocol.py
ruff check .
ruff format --check .
python devtools/devguide_index.py --check
```

For these runs `PYTHONPATH` selected checkout `src` and `examples` plus the
existing pytest-receptor package. `ALLOMT_MILESTONE_DATA` selected the shared
AlloMT root, and `ALLOMT_PENTALANINE_H5` selected MolSysMT's pinned fixture.
Every scientific subprocess used one native thread, nice 17, a 4 GiB address-
space ceiling and a 60-second timeout. Caches and pytest state used the owned
`/tmp/allomt-next-ten.vYvEdU` scratch directory; no new environment was created.

## Reproduction

Use the existing shared profile and obtain an appropriate resource allocation
for any larger run. The following are the bounded scientific entry points;
`inputs` denotes `/fast_data_2/MolI/allomt/local_data`, and `output` must be an
owned scratch directory. Export `PYTHONPATH=src:examples` in the active shared
environment and bound native threads as above.

```bash
python examples/compare_grb2_epistasis.py \
  --inputs "$inputs/references/predictive_allostery" \
  --output "$output/grb2-epistasis.json" --bibtex "$output/grb2-epistasis.bib"
python examples/compare_laci_transfer_blocks.py \
  "$inputs/references/independent_allostery/laci-compiled.csv" \
  --bibtex "$output/laci-blocks.bib" > "$output/laci-blocks.json"
python examples/compare_sequential_controls.py \
  --pentalanine ../molsysmt/molsysmt/data/h5/traj_pentalanine.h5 \
  --output "$output/sequential-controls.json" --bibtex "$output/sequential-controls.bib"
python examples/compare_hcn4_population_cycle.py \
  --output "$output/hcn4-population-cycle.json" --bibtex "$output/hcn4-population-cycle.bib"
```

All four entry points completed on the final implementation. Check retained
artifacts from the shared data root using:

```bash
sha256sum --check replays/sequential-allostery/issue-94/SHA256SUMS
```

The original HCN4 supplement is retained unchanged under
`references/sequential_allostery/hcn4-supplement.pdf`; its publisher notices and
license remain applicable. Only the small factual input transcription is in Git.
No new simulation, raw-spectrum fitting or competition-curve fitting is claimed.

## Failed attempts and limits

The first scientific test batch exposed an attribution compatibility regression
in the existing partial-rescue branch; it was corrected and retested. A first
GRB2 run completed calculations but used an unsupported bibliography-export
method; the corrected example reran completely. A requested PDF rendering
utility was unavailable; the publisher's PDF text/table and browser screenshot
route supplied the source inspection. No rendering dependency was installed.

The PFK dense attempt is retained as exit 124 after 60.10 seconds, peak RSS
744,856 KiB, with no result or bibliography. Original stdout/stderr were empty.
The protocol and full timed command are retained; no stage-specific fault can
be assigned from that record. Provider worktrees changed concurrently. The
environment file is a closeout snapshot, not proof of exact PFK launch revisions.
No native solver code was modified and no longer retry was attempted.

LandscapeMT source `3807806f00b53fb2769acdbf1f404b8888c08d15` again failed before
executing `basin_populations`, due to the eager BenchLab native import.
[The proposed provider change](landscape-provider-proposal.md) was delivered in
[LandscapeMT #7, comment 23540](https://git.uibcdf.org/MolI/landscapemt/issues/7#issuecomment-23540).
The real three-case handoff remains pending under AlloMT #88. No patched-source
or mocked-provider run is reported as receiving.

The full profile/admission and hosted CI gates remain owned by AlloMT #1. An
internal source checkpoint and focused passing tests do not qualify those gates.
Publication and exact-commit CI observations are appended to the owning issues.
