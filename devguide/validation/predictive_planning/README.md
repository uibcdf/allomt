# Predictive-planning execution receipt

**31 December 2026 · [MolI/allomt #93](https://git.uibcdf.org/MolI/allomt/issues/93).**
The [maintained study](../../predictive_planning.md) maps all ten milestones
to executed results and specific remaining dependencies. This is a development
checkpoint, not a release, full-suite qualification or global scientific validation.

## Inputs and protocol

- [Frozen GRB2 forecast](grb2-forecast.json), SHA-256
  `38b806da168910de5c141f3e2a8da0b278404389a1409507a4bd1abd56ec3e4e`.
- [Original input receipts](source-inputs.json), including partial archive
  retrieval scope, exact entry identities, sizes, CRC and SHA-256.
- [Site execution inputs and costs](site-inputs.json), including unavailable
  PFK mechanics rather than an invented rank or completed runtime.
- [Portable numerical outcomes](outcomes.json): GRB2, LacI and site utility.
- [Development package identities](environment.json). Installed version
  metadata do not identify the uncommitted AlloMT source used during development.

The original [freeze](https://git.uibcdf.org/MolI/allomt/issues/93#issuecomment-23272)
predates aggregate outcome evaluation. The [calibration amendment](https://git.uibcdf.org/MolI/allomt/issues/93#issuecomment-23288)
records the WT offset and lowercase `wt` input guards that stopped the first
GRB2 and LacI runs. Those failures produced no comparison results. Subsequent
edits add explicit tie reporting, attribution and validation; the frozen scores,
study thresholds and nomination rules are preserved. The GRB2 prediction replay
is byte-identical to the frozen forecast.

## Executed checks

The focused working-tree run passed **84 tests** in 5.78 seconds with the
real Ackredit and Sabueso integrations enabled and all requested shared data
available. No tests in that selection skipped. The selected files cover:

```text
tests/test_mechanism_planning.py
tests/test_target_evidence.py
tests/test_predictive_planning_cases.py
tests/test_method_credit.py
tests/test_measurement_planning.py
tests/test_response_scales.py
tests/test_import.py
tests/test_reporting_protocol.py
tests/test_independent_validation_cases.py::test_accession_hits_do_not_imply_curated_measurements
```

Also executed `ruff check .`, `ruff format --check .`,
`devtools/devguide_index.py --check` and `git diff --check` successfully.
The information example and saved site summary run with `python -S`.
The original target archive replays with zero network attempts. Bad target
or source IDs stop before retrieval; synthetic controls never earn source
verification. Information checks include exact uninformative likelihoods,
unequal priors, failed acquisition, zero-probability outcomes, budgets and ties.

Native molecular runs used public MolSysMT/ElastNetMT operations. The GRB2
forecast reproduces, and the AR/HIF-2α cases retain their previous ranks.
The real LandscapeMT public import fails before estimator execution because
its native extension is absent. The import traceback is retained in shared data.
The remote provider main and empty release inventory were checked separately.

ElastNetMT was being developed concurrently: its checkout advanced from
`82b80ef` to `421a9bf` and acquired unrelated edits. AlloMT preserved that work.
The frozen GRB2 result and its exact replay are the scientific evidence here;
neither this record nor the package's `0.3.1` metadata qualifies a clean provider
artifact. TopoMT also exposes development-version metadata. Consumer science
and provider admission remain separate.

## Resources and retained evidence

Used the existing `MolI_dev@3.14` environment, one native thread, niceness 17,
4 GiB address-space and 60-second process limits. Measured AR/HIF-2α resource
cost includes imports and the complete case. No environment, build or production
simulation was created. The temporary sparse ZIP only held the central directory;
there was no 575 MB full-archive acquisition.

Keep originals in `references/predictive_allostery/`, and full replays,
bibliographies and validation logs in `replays/predictive-allostery/issue-93/`
under the [shared data root](../../shared_development_data.md), with `moli-users`
access. AlloMT owns these retained resources; review when #93 closes, inputs
change or the comparison is replaced. The task's temporary extraction files,
article-screening XML, caches and scratch directory are retired at closeout.

Full-suite execution still requires an operator-approved heavy-work turn under
the active Ixtlilton policy. The selected checks do not clear that backlog.
[AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1) owns CI/admission evidence.
The final #93 issue checkpoint records the published commit, clean-tree check,
checks on that exact commit and observed hosted CI status. No success is inferred
from a queued run or a workflow that fails before tests start.
