---
summary: Review earlier scientific operations and credit overlap, ranking and epistasis criteria.
issue: MolI/allomt#60
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [attribution, methods]
guard: tests/test_method_credit.py
normative: devguide/scientific_credit.md
blocked_by: []
supersedes: []
---

# Which historical comparisons apply a published criterion?

## What

[AlloMT #60](https://git.uibcdf.org/MolI/allomt/issues/60) continues
[the first client review](../archive/method_credit.md). Review the public operations
at `fcd67c1`, separating local scientific decisions from established criteria,
provider calculations and source measurements.

## How

Check the equations and branches in the package, the primary works and
the provenance fields used by the existing offline examples.

## Why

The first client covered the recent mechanism comparisons. Site recovery,
rank aggregation and mutation cycles provide earlier test cases.

## What was refuted

Direct response recovery can still be evaluated when one of the four
responses required to measure epistasis is absent.

## Scope and exclusions

Review package operations, without treating example-specific statistical
callbacks, provider internals or a motivating study as executed methods.

## Acceptance criteria

- Verify overlap and rank criteria, including ties and empty outcomes.
- Separate phenotypic epistasis from rescue, and method from dataset.
- Reuse source records for directly compared conformational estimates.
- Compare new results to the existing examples and test real capture.

## Outcome

The [credit guide](../scientific_credit.md) identifies the source and
scope of each added criterion. The following inventory reconciles all
60 public functions at `fcd67c1` with the scope of this review.

| Primary responsibility | Public entry points |
| --- | --- |
| Methods with direct credit | `assess_mutation_epistasis`, `assess_mutation_rescue`, `assess_thermodynamic_coupling`, `combine_site_ranks`, `compare_communication_routes`, `compare_two_state_exchange`, `decompose_reporter_fluctuations`, `evaluate_site_recovery`, `predict_ensemble_linkage` |
| Curated measurements only | `compare_state_kinetics`, `compare_state_populations` |
| Supplied method evidence or provider calls | `analyze_candidate_sites`, `assess_sites`, `assess_spectral_site_evidence`, `capture_ensemble_site_features`, `capture_site_features`, `compare_site_motion`, `compare_site_states`, `evaluate_site_poses`, `generate_site_pharmacophores`, `prioritize_apop_size_adjusted` |
| Local rankings and structural controls | `compare_site_regions`, `extract_distal_footprints`, `prioritize_matched_sites`, `prioritize_residue_matched_sites`, `prioritize_residue_matched_state_sites`, `prioritize_sites`, `prioritize_state_design_sites`, `prioritize_state_selective_sites` |
| Fixed paths, ensembles and model interpretation | `compare_ensemble_routes`, `compare_ensemble_site_availability`, `evaluate_ensemble_site_panel`, `evaluate_ensemble_site_relay_panel`, `explain_state_design_site`, `map_mutation_hypothesis`, `select_ensemble_sites` |
| Assay and intervention contrasts | `assess_functional_dose_profile`, `assess_functional_modulation`, `assess_mutation_sensitivity`, `assess_paired_functional_dose_profile`, `assess_paired_functional_modulation`, `compare_mutation_modulation`, `compare_response_scales` |
| Assembly profiles and supplied mixture models | `assess_assembly_function`, `compare_assembly_distributions`, `compare_assembly_responses`, `select_assembly_candidates` |
| Evidence composition, validation and planning | `assemble_conformational_design_evidence`, `attach_state_kinetics`, `evaluate_design_decision_panel`, `evaluate_dose_selectivity_panel`, `identify_measurement_gaps`, `plan_measurements`, `select_allosteric_candidates`, `select_allosteric_doses`, `select_conformational_candidates`, `select_functional_candidates`, `select_functional_candidates_across_contexts`, `summarize_recovery_panel` |
| Recorder switch | `attribution` |

For the remaining groups we found no additional specific method to
attribute from the evidence reviewed. This is a routing decision for the
package API. It does not claim exhaustive historical priority, ownership
of provider methods or coverage of all example datasets.

- A force response and an observed displacement motivate an alignment
  comparison. [The signed cosine](../../src/allomt/site_motion.py)
  preserves incoming force-response evidence. It does not rerun PRS.
- [Fixed-path support](../../src/allomt/ensemble_routes.py) counts contact
  patterns. A user-supplied path alone does not show how it was found.
- [Paired effects](../../src/allomt/functional_replicates.py) accept a
  caller's interval function. An example choosing Student intervals or
  Bonferroni correction does not establish that another caller used them.
- The explicit epistasis assessment keeps its criterion when a missing
  arm leaves the additive test incomplete. In a rescue assessment the
  epistasis term is optional. Both masked LacI controls keep only the
  measurement source. All 18 complete cases include both references.

With site packages available and Ackredit recording enabled, the LacI
report and both Aurora A population and kinetics reports matched the
previous source after excluding attribution fields. The previous execution
receipts are unchanged. [Credit tests](../../tests/test_method_credit.py)
also check a reused directional rate in a separate capture.
