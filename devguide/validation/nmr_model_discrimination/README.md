# R18 execution receipt

**Owner:** [AlloMT #95](https://git.uibcdf.org/MolI/allomt/issues/95).
**Date:** 2026-12-31. [Scientific contracts and ten outcomes](../../nmr_model_discrimination.md).

## Executed evidence

- 185 selected scientific tests passed, including 16 R18 cases, existing
  mutation/assembly/planning controls, real Ackredit sessions and pinned inputs.
- The reporting test passed; Ruff lint/format, generated indexes, changed
  documentation links and retained artifact/source checksums passed.
- Standalone controls passed with Python site initialization disabled and
  Ackredit unavailable. All 91 exported public functions are named in CAPABILITIES.
- The HCN4 molecular replay gives state nonadditivity 1.404285 and 23.647066;
  this is an observed four-ligand diagnosis under the original calibration.
- LacI metadata yields zero eligible same-date four-arm cycles among nine doubles.
  No new double-mutant functional outcomes were analyzed.
- One PFK run reached exit 124 at 60.06 seconds. Pocket detection completed in
  49.755 seconds; modes were unfinished. Peak RSS was 631,044 KiB. The launch
  snapshot identifies the actual provider commits, distinct from closeout.
- LandscapeMT is uninstalled; its actual flat-source import fails on `_rust`
  through eager `benchlab` loading. No provider equilibrium calculation ran.
  An initial wrong `src`-layout probe is explicitly retained as a discarded
  consumer probe, not counted as evidence of the provider defect.

The journal reports completed stages and the last started operation; it does not
identify the internal fpocket4 kernel responsible for the cost. Source handoff
does not establish installed-package qualification, full-suite success, CI success
or release readiness. No operator heavy-work turn was allocated.

## Inputs, artifacts and resources

Use [source identities](source-inputs.json), [environment](environment.json),
[launch snapshot](pfk-launch.json), [stage journal](pfk-stages.jsonl),
[outcome summary](outcomes.json), [artifact checksums](artifacts.json) and
[executed cleanup](cleanup.json).
The retained raw artifacts live at
`replays/nmr-model-discrimination/issue-95/` relative to
`/fast_data_2/MolI/allomt/local_data/`. They are owned by AlloMT #95; review on
provider/empirical receiving or the next release qualification. Shared permissions
follow the [data policy](../../shared_development_data.md).

HCN4 reuses the exact R17 input JSON and original supplement checksum recorded
there. LacI reuses `references/independent_allostery/laci-compiled.csv`, SHA256
`69bb8960329ae7a40e36f61f7df931a68c417214a9519b18ba10682ae5d96aa9`.
PFK reuses the frozen R17 dense protocol and its two pinned structures. No new
raw NMR dataset, dynamics trajectory, provider build or environment was created.

Every scientific process used one native thread, niceness 17, a 4 GiB address-space
ceiling and a 60-second timeout. Work was sequential; the PFK diagnostic had no
concurrent owned scientific run. The initial host observation showed about
40 GiB available RAM, no memory/I/O pressure and competing CPU demand. PFK received
98% of one CPU. These observations are not a scheduler reservation or a qualified
whole-family cgroup. Scratch and caches used the owned `/tmp/allomt-r18.kFjr6L`
directory and are retired after retained evidence is checked. Existing shared
environments, provider work and preexisting checkout caches are preserved.

## Commands

Use the existing `MolI_dev@3.14` profile. Set `PYTHONPATH=src:examples` plus the
existing pytest-receptor provider location when needed; use one native thread
and the recorded process limits. `ALLOMT_MILESTONE_DATA` selects the shared root;
`ALLOMT_PENTALANINE_H5` selects MolSysMT's pinned pentalanine fixture.

```bash
python -m pytest --receptor=llm \
  tests/test_nmr_model_discrimination.py tests/test_sequential_validation.py \
  tests/test_mechanism_planning.py tests/test_functional_mutation.py \
  tests/test_site_coevolution.py tests/test_cards.py tests/test_cards_sampling.py \
  tests/test_ensemble_linkage.py tests/test_assembly_function.py \
  tests/test_method_credit.py tests/test_predictive_planning_cases.py
python -m pytest --receptor=llm tests/test_reporting_protocol.py
ruff check .
ruff format --check .
python devtools/devguide_index.py --check

python examples/compare_nmr_model_controls.py \
  --output "$output/controls.json" --bibtex "$output/controls.bib"
python examples/compare_hcn4_population_cycle.py \
  --output "$output/hcn4.json" --bibtex "$output/hcn4.bib"
python examples/check_laci_cycle_blocks.py \
  --table "$inputs/references/independent_allostery/laci-compiled.csv" \
  --output "$output/laci-coverage.json"
```

`output` must be an owned scratch directory. The PFK command below records the
attempt, not an instruction to repeat an unmodified timeout. Resume after the
owner profiles the stage or an appropriate larger execution budget is admitted.

```bash
python examples/evaluate_design_panel.py --structures "$inputs/structures" \
  --manifest devguide/validation/sequential_validation/pfk-dense-protocol.json \
  --case bs_pfk --output "$output/pfk.json" --bibtex "$output/pfk.bib" \
  --stage-events "$output/pfk-stages.jsonl"
```

References are verified against the original CHESCA PNAS paper, CHESPA Biophysical
Journal paper and Brier's AMS publication. The HCN4, epistasis, bootstrap and
information references reuse the previously verified records. Original method,
primary data and executed software remain separate in the retained bibliographies.
