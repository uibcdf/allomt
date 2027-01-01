# R19 execution receipt

**Owner:** [AlloMT #96](https://git.uibcdf.org/MolI/allomt/issues/96).
**Date:** 2026-12-31. [Ten milestones and scientific contracts](../../nmr_functional_validation.md).

## Executed evidence

- 160 selected scientific/receiving tests pass, including 20 R19 test cases,
  existing NMR, mutation, mechanism-planning, communication and real Ackredit checks.
- The five new examples execute on the existing shared `MolI_dev@3.14` environment.
  PKA receives 12 pinned tables, HCN4 evaluates 768 finite scenarios, GRB2 evaluates
  602 abundance-preserved cycles, and DHFR evaluates 12 paired-mask configurations.
  Analytical controls cover paired CHESPA, dependent observations and forecast
  partition. No new dynamics or native build was needed.
- The standard-library example also executes with Python site initialization
  disabled and Ackredit unavailable. Core imports introduce no new runtime
  dependencies. All 98 exported public functions are named in CAPABILITIES.
- Original methods, data and software are separate in the saved bibliographies.
  Real-session exclusion tests cover unused methods and the corrected GRB2
  Spearman/SciPy over-credit. A first DHFR attempt omitted the provider's opt-in
  attribution context and failed its credit guard. The consumer context was
  corrected; the final run captures provider credit. No provider defect is inferred.

See [outcomes](outcomes.json), [input identities](source-inputs.json),
[PKA checksums](pka-inputs.json), [environment](environment.json),
[executed source digests](source-manifest.json), [retained artifacts](artifacts.json)
and [cleanup](cleanup.json). Relevant Ruff, index, reporting, link and checksum
checks are retained with the run evidence. This is source-level bounded receiving,
not installed-package qualification, full-suite/CI success or release readiness.

[Provider closeout](provider-state.json) preserves MolSysMT's 58-behind state,
ElastNetMT's 40-ahead state and concurrent ElastNetMT/TopoMT working changes.
The environment head observation is not a launch attestation. A final bounded
DHFR replay therefore retains before/after ElastNetMT Python source hashes in
the raw result, summarized in [its provider receipt](dhfr-provider.json).
The source bytes remain identical across that replay and its numerical outcomes
match the earlier run. No provider changes were merged, reset or overwritten.

## Inputs and retained resources

PKA original archive, Readme, repository metadata and unmodified extracted tables
live at `references/pka_nmr/` relative to the
[shared data root](../../shared_development_data.md),
`/fast_data_2/MolI/allomt/local_data/`. The archive SHA256 is
`7ba95d9cabfd84b7f10705e79f34fb43904c83c5c2d052e04a8f30d32b231ace`.
Source: [Minnesota deposit](https://doi.org/10.13020/7DB9-VD97), CC BY 3.0 US.
The [frozen protocol](../../pka_nmr_receiving.md) was posted in comment 23853
before numerical analysis. Dataset files are unmodified; derived analysis and
exclusions are AlloMT adaptations. The 12 files include alternative JC
representations, not three independent constructs. Assignment discrepancies
prevent a cross-construct conclusion; the raw records are not silently repaired.

HCN4 reuses R17's rounded input and exact supplement checksum. GRB2 reuses
`references/predictive_allostery/model_data.txt`; DHFR reuses
`structures/1RX2.pdb`. Each example verifies the input identities recorded above.
No raw input is fabricated to supply missing uncertainty, activity or cycle arms.

Raw results, bibliographies and run logs live at
`replays/nmr-functional-validation/issue-96/` under the same shared root.
Owner: AlloMT #96. Review trigger: PKA assignment/functional receiving, changes
to the method contracts, or the next release qualification. Retained shared
directories use mode 2770 and files 0660 with host group `moli-users` (GID 2002).
Owned scratch `/tmp/allomt-r19.l9jBjA` and its caches are removed after preservation
and integrity checks. Existing environments, provider trees and preexisting
checkout caches are preserved.

Every scientific process used one native thread, niceness 17, a 4 GiB address-space
ceiling and a 60-second timeout, sequentially. These limits do not constitute a
scheduler reservation or full cgroup qualification. No operator heavy-work turn
was allocated. Unchanged PFK/LandscapeMT failures were not repeated; their owning
issues and the R18 receipts remain authoritative for those unreceived operations.

## Reproduce

Use the named shared environment and the recorded limits. Set `PYTHONPATH=src:examples`
plus the existing pytest-receptor provider location when required. Set
`ALLOMT_MILESTONE_DATA` to the shared root for pinned-data tests. `inputs` below
denotes that root; `output` must be an owned scratch directory.

```bash
python -m pytest --receptor=llm \
  tests/test_nmr_functional_validation.py tests/test_nmr_model_discrimination.py \
  tests/test_sequential_validation.py tests/test_mechanism_planning.py \
  tests/test_functional_mutation.py tests/test_communication.py \
  tests/test_communication_flow.py tests/test_ensemble_routes.py \
  tests/test_method_credit.py tests/test_predictive_planning_cases.py
python -m pytest --receptor=llm tests/test_reporting_protocol.py
ruff check .
ruff format --check .
python devtools/devguide_index.py --check

python examples/compare_pka_nmr_panel.py \
  --inputs "$inputs/references/pka_nmr/tables" \
  --output "$output/pka.json" --bibtex "$output/pka.bib"
python examples/compare_hcn4_calibration_sensitivity.py \
  --output "$output/hcn4-sensitivity.json" --bibtex "$output/hcn4-sensitivity.bib"
python examples/compare_grb2_sign_epistasis.py \
  --inputs "$inputs/references/predictive_allostery" \
  --output "$output/grb2-signs.json" --bibtex "$output/grb2-signs.bib"
python examples/compare_dhfr_route_pairs.py \
  --structure "$inputs/structures/1RX2.pdb" \
  --output "$output/dhfr-pairs.json" --bibtex "$output/dhfr-pairs.bib"
python examples/compare_dependent_evidence.py \
  --output "$output/controls.json" --bibtex "$output/controls.bib"
python -B -S examples/compare_dependent_evidence.py --output "$output/standalone.json"
```

The final published source and CI state are recorded in the owning issue. Preserve
missing CI evidence under AlloMT #1; passing local focused checks does not clear
the full-suite or admission backlog.
