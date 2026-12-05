# Development checkpoint before the application pilot

**Date** 2026-12-05.
**Phase** Close the current development increment on Forgejo `main` and pause.
Resume with a concrete study and use its results to decide the next changes.
[Closing report](archive/pre_pilot_checkpoint.md) ·
[AlloMT #26](https://git.uibcdf.org/MolI/allomt/issues/26)

## Source, scope and working records

The verified scientific source is
[`638f33337c0372f34dad0d151e5327c7d7c51826`](https://git.uibcdf.org/MolI/allomt/src/commit/638f33337c0372f34dad0d151e5327c7d7c51826).
The checkpoint updates documentation and retains the earlier dated pause
snapshot in Git history. The earlier snapshot documents the GitHub account
suspension and the conditions in force in November.
[Historical November snapshot](https://git.uibcdf.org/MolI/allomt/src/commit/0689a9f1a00bf57fbe646d15fa4556d530686cee/devguide/CHECKPOINT.md)

- [Implemented capabilities](CAPABILITIES.md) maps the callable workflows
  to their inputs, outputs and component owners.
- [Sample cases](COOKBOOK.md) covers the runnable examples, structural and
  assay benchmarks, analytic controls and optional provider receiving test.
- [Shared data](shared_development_data.md) records the reusable inputs,
  retained outputs and scratch cleanup procedure on Ixtlilton.
- [Design discussion](DESIGN_DISCUSSION.md) preserves the accepted objectives
  and the shift to a case-led development phase. The [roadmap](ROADMAP.md)
  records delivered increments and the next stage.

## Local closeout evidence

Runs used the exact source archive on Ixtlilton in `MolI_dev@3.14` with
Python 3.14.10. The selected suite passed **152 tests** across 18 files,
including structural handoff, ensembles and routes, functional and dose
decisions, mutations, conformational and equilibrium evidence, assembly
selection, measurement planning and the report lifecycle.

| Replay | Observed result |
| --- | --- |
| mGluR2 versus mGluR3, BINA and MNI-137 | Output matched the prior report's SHA-256. [Receipt](validation/mglur2_mglur3_dose_selectivity_execution.json) |
| CaSR mutation sensitivity | Output matched the prior report's SHA-256. [Receipt](validation/casr_mutation_sensitivity_execution.json) |
| PKM2 assembly selection | Output matched the prior report's SHA-256. [Receipt](validation/pkm2_assembly_selection_execution.json) |
| Abl occupancy, complete routes and relay | Shared structural inputs passed their checksum manifest. The JSON reproduced the retained results, with a difference in the reported MolSysMT version string from the active editable environment. [Receipt](validation/ensemble_site_relay_panel_execution.json) |
| Prepared TcTIM, 1TCD and 1SUX | Produced four native BTS pharmacophore hypotheses and reproduced the expected incomplete-connectivity diagnostic in the deposited-ligand control. [Receipt](validation/tctim_protein_handoff_execution.json) |

The [cookbook](COOKBOOK.md) links the earlier installed runs and individual
scientific receipts at their own source revisions. The current checks are
local and targeted. Hosted checks for the scientific baseline were
[CI waiting](https://git.uibcdf.org/MolI/allomt/actions/runs/143) and
[suite policy failed](https://git.uibcdf.org/MolI/allomt/actions/runs/144).
The [closeout issue](https://git.uibcdf.org/MolI/allomt/issues/26) records
the hosted results for the published checkpoint.

## Open follow-ups

The tracker review found no open pull requests and no commissioned scientific
increment left in progress. The latest structural benchmark is archived under
[AlloMT #25](https://git.uibcdf.org/MolI/allomt/issues/25).

| Issue | Next action and owner |
| --- | --- |
| [AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1) | Component maintainers and the hosting owners must establish runner availability, a supported reusable-policy route and the remaining admission checks. [Admission evidence](ADMISSION.md) · [Forgejo coordination](https://git.uibcdf.org/MolI/MolI-git/issues/9) |
| [AlloMT #3](https://git.uibcdf.org/MolI/allomt/issues/3) | Researcher and maintainers select the application pilot when work resumes. The issue tracks the continuing design discussion. [Decision record](DESIGN_DISCUSSION.md#r09--resume-with-an-application-pilot-2026-12-05) |
| [AlloMT #4](https://git.uibcdf.org/MolI/allomt/issues/4) | Diego records the remaining signed-in Discussions UI checks under the existing review date, 2026-12-15. [Current observations](discussions.md#checkpoint-observation-2026-12-05) |

The source tag `0.1.0` has its own prior delivery record.
[AlloMT #5](https://git.uibcdf.org/MolI/allomt/issues/5)

## Resume with a concrete study

1. In the design discussion, choose the biological system, allosteric
   question and a result that would inform a decision. Identify the available
   structures, observations and experimental context.
2. Choose the existing workflows applicable to that question and replay a
   nearby cookbook case for a reference before running the pilot. Keep the
   pilot inputs, criteria, results and evidence gaps traceable.
3. Use the observed strengths and limitations to prioritize further work.
   Route allostery-specific changes through AlloMT and provider work through
   the owning component. [Component responsibilities](COMPONENT_RESPONSIBILITIES.md)
