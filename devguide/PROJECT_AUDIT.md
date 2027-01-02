# AlloMT project audit after R22

**1 January 2027, Mexico City.** Scientific source reviewed and replayed
at [`3e198ab3fe79`](https://git.uibcdf.org/MolI/allomt/src/commit/3e198ab3fe79eef2200be69ec2f7d9307242d555).
The [December capability audit](CAPABILITY_AUDIT.md) retains the complete
N01–N13 and P01–P10 map. This review updates the scientific and delivery
decisions that changed through R22.

AlloMT is an active incubating research toolkit. It can compare measured
responses and test explicit allosteric hypotheses with heterogeneous
evidence. The strongest new results are scoped model comparisons, including
comparisons where simple controls win. The near-term scientific priority
is a frozen comparison on an independent functional endpoint. In parallel,
make a few of the best-supported workflows usable and verifiable from an
installed distribution.

## Scientific evidence by question

| Question | Where the evidence stands | What would advance the conclusion |
| --- | --- | --- |
| Can we nominate sites and explain communication paths? | Mechanical, path, current, mask and same-frame route operations run. In Abl the shared relay matches the four resolved observations as well as the full route family. In DHFR the strong effect of masking an intermediate pair at 7 Å disappears at 9 Å, and a uniform-cost graph reproduces the strongest effect qualitatively. | Freeze intermediate nominations and distinct predictions from weighted paths, unit current and simpler contact controls. Test them against withheld functional interventions with basal activity or abundance controls. [Abl](ensemble_site_relay_panel.md) · [DHFR masks](nmr_functional_validation.md#paired-communication-masks) · [Controls](evidence_calibration.md) |
| Can we infer functional signs and choose additional measurements? | Paired profiles, mutation contrasts, forecast scoring and finite measurement planning work. LacI R22 gives mixed date-level transfer results. The best observed gain against the selected single dose in the second panel is 0.1383 bits per date over three reserved dates from the same study. The labels there identify constructs. | Compare against a prior-only forecast and a single reading selected on calibration data. Reserve independent data with the actual endpoint of interest, coverage of all outcome categories and documented cost. [Functional transfer](response_transfer_panel.md) · [LacI comparisons](measurement_value.md#laci-comparisons-with-date-level-pairing) |
| Can NMR identify an allosteric mechanism? | PKA shift comparisons, CHESCA and CHESPA implementations give testable hypotheses. Across three cutoffs only three and five pairs persist in both nuclei in the two construct panels. The common residue axis is provisional. | Resolve assignment discrepancies and validate a fixed analysis against independent replicate shifts and matched functional labels. [PKA threshold comparison](measurement_value.md#pka-sensitivity-across-the-cutoff-grid) · [Assignment receipt](nmr_functional_validation.md#nmr-contracts-and-pka-case) |
| Can populations, kinetics or disorder explain function? | Known-state controls show that even mutually agreeing runs can miss a state and reverse a linkage forecast. The HCN4 transition-only substituent model underpredicts in all 768 explored calibrations. CARDS eligibility is executable, with a sufficiently sampled molecular disorder contrast still missing. | Qualify actual provider basin assignments and support, then assess independent starts and incomplete sampling. Test prospective functional linkage only with matched microscopic calibration. Receive eligible disorder traces before judging a molecular CARDS ranking. [Missing states](linkage_sampling.md) · [HCN4](nmr_functional_validation.md#hcn4-and-grb2-cases) · [CARDS](sequential_validation.md#cards-support-and-recording-cadence) |
| Can mutation, assembly or design explain a functional intervention? | GRB2 supplies retrospective double-mutant measurements. The R22 assembly solver passes exact control cases. Pharmacophore and prepared-pose workflows assess supplied candidates, with an assembly-specific activity comparison and end-to-end bitopic design still open. | Match absolute activity and composition for the same preparation and exposure before estimating shared state activities. Keep simultaneous two-site engagement, functional selectivity and design generation as independent research objectives. [GRB2](nmr_functional_validation.md#hcn4-and-grb2-cases) · [Assembly](measurement_value.md#fit-common-absolute-assembly-activities) · [Objectives](OBJECTIVES.md) |
| Can we find reported allosteric ligands by target? | N03 moved from open to partial. The Sabueso driver receives search and DOI results, while AlloMT assembles curated observations with exact contexts. In the recorded cases, the broad responses missed both curated papers, and GCK had no curated observation. | Verify target and construct matching, source and site coverage, and disagreement handling with an independently curated target panel. Keep retrieval and molecular inference as distinct operations. [Target evidence](independent_validation.md#1-target-level-literature-evidence) |

The reviewed source still offers building blocks for N09 (bitopic design)
and P10 (generation with state and functional constraints), with their
direct workflows open. N06 (learned prediction) needs a defined task,
lawful benchmark data, independent splits and a competitive baseline.
Keep all three objectives in the programme. The next functional comparison
can supply validation criteria useful to multiple method families.

### Additional LacI baseline check

Using the replayed R22 data, compare absolute log loss against a prior-only
forecaster with the same equal construct priors, `log2(number of constructs)`.
For the single and adaptive policies, take the unweighted mean of the
stored date-level losses in each scenario's `gain.best_single.blocks`.
These are exploratory comparisons of frozen outputs.

| Panel | Reserved dates | Prior only | Calibration-selected single | Lowest of six adaptive scenarios |
| --- | ---: | ---: | ---: | ---: |
| WT/Q21A/Y20I | 22 | 1.5850 | 1.6139 | 1.5445 |
| F164T/Q294V | 3 | 1.0000 | 0.8050 | 0.6667 |

Units are bits per date with lower values preferred. Twelve of the 22 dates
in the first panel contain only WT and none covers all three constructs.
All three dates in the second panel cover both constructs. The best
single reading loses to the equal-prior forecast in the first panel.
Even the lowest adaptive loss there improves on the prior by only about
0.0405 bits per date. The minimum across six scenarios describes the
observed range and does not select a policy for subsequent evaluation.
The two panels share a study and assay. Preserve class coverage and reserve
a fresh independent panel before interpreting additional measurements as
beneficial for functional or mechanistic decisions.
[Replay inputs and commands](validation/measurement_value/README.md)

## Software and reproducibility

- The public namespace contains **111 functions and 357 classes**, compared
  with 72 functions at the December audit. All 111 functions are named in
  the capability catalogue. An inventory found 106 test modules, 139 Python
  example files and 65 of the functions named in the 322-line README. Use a
  short set of question-led entry points and retain the catalogue for the
  full surface. [Capabilities](CAPABILITIES.md) · [Cases](COOKBOOK.md)
- **93 selected tests passed** in 4.08 seconds with Python 3.14.10,
  pytest 9.2.0, pytest-receptor 1.2.2, NumPy 2.5.5, NetworkX 3.7 and
  Ackredit 0.12.2+24.gab80cbb. Collection found 1,162 cases and executed
  zero tests in that separate collection command. The tests imported the
  reviewed checkout with `PYTHONPATH=src:examples` and the cached receptor
  path. This review did not execute the complete suite.
- All 40 shared artifacts listed by the R20, R21 and R22 manifests matched
  their sizes and SHA-256 digests. The two R22 molecular scripts regenerated
  byte-identical JSON and bibliographies. The assembly script regenerated
  byte-identical JSON with Python's `-S` flag. The bounded runs used single
  native-thread settings, niceness 17, a 4 GiB address-space limit and a
  60-second wall limit per process. The focused suite selected
  `test_measurement_value`, `test_paired_evidence`, `test_evidence_calibration`,
  `test_nmr_model_discrimination`, `test_nmr_functional_validation`,
  `test_communication_flow`, `test_method_credit` and
  `test_reporting_protocol`, with `--receptor=llm`.
  [R20](validation/evidence_calibration/manifest.json) ·
  [R21](validation/paired_evidence/manifest.json) ·
  [R22](validation/measurement_value/manifest.json)
- In the shared development prefix, isolated `python -I` still imported
  the checkout through its development installation. The installed smoke
  rejected that path, as designed. Its distribution metadata described
  `0.1.0+142.g260e609`, separate from the source under test. The routine
  CI fixture pins receptor 1.1.0 and does not require NumPy or Ackredit,
  which current scientific and credit tests can skip when unavailable.
  The workflow's installed smoke covers one communication case. A clean,
  exact-revision wheel and the optional scientific test profile require
  their own execution evidence. [Fixture](../devtools/conda-envs/test_env.yaml) ·
  [Installed smoke](../devtools/smoke_installed.py) · [Admission](ADMISSION.md)
- Forgejo listed 13 open AlloMT issues and no releases in its release
  response. Eight issues (#92–#99) cover successive validation rounds
  and partly overlap on independent evidence and provider receiving.
  Route each new result to the corresponding existing follow-up.
  For the audited source, routine CI #289 was waiting and policy
  #290 reported failure with no recorded start. Hosted execution is still
  unverified. The interim coordinated manual Linux route belongs under
  AlloMT #1. [CI #289](https://git.uibcdf.org/MolI/allomt/actions/runs/289) ·
  [Policy #290](https://git.uibcdf.org/MolI/allomt/actions/runs/290) ·
  [AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1) ·
  [MolI-git #9](https://git.uibcdf.org/MolI/MolI-git/issues/9)

## Recommended work order

1. **Commission one independent functional comparison.** First check data
   eligibility under the R22 and earlier route follow-ups. Select a measured
   effect with compatible controls, independent experimental blocks and
   enough outcome coverage. Freeze split, endpoint, comparators and a
   meaningful improvement before evaluating. Start with existing assay data
   suitable for functional transfer or an intermediate-intervention test.
   Complete the work with per-block predictions and losses, costs, evidence
   of overlap or independence, and a documented decision including adverse
   and inconclusive outcomes. Keep known LacI panels as repeatable controls.
   [#99](https://git.uibcdf.org/MolI/allomt/issues/99) ·
   [#97](https://git.uibcdf.org/MolI/allomt/issues/97)
2. **Make three workflows easy to receive.** Start with paired functional
   response, communication with controls, and forecasting or experiment
   choice. For each, supply a portable input, the necessary environment and
   provider versions, one command, expected outputs, the limits on claims
   and Ackredit provenance. Use the existing operations, examples and
   cookbook. A reader should be able to reproduce each case from an
   installation outside the checkout.
3. **Qualify a dated software checkpoint.** Under #1, obtain an admitted
   manual validation turn for the current source and exact installed
   artifact. Record test selection, skips by cause, test results, installed
   provenance and dependency closure. Exercise NumPy, Ackredit and the
   relevant provider integrations in a declared profile. The existing
   Python 3.11–3.14 target needs applicable matrix evidence before broader
   qualification. Use #1 to route the evidence.
   [AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1)
4. **Advance empirical inputs with separate owners.** While the primary
   comparison runs, seek matched labels and replicate shifts for PKA and
   same-exposure composition and absolute activity for PKM2. LandscapeMT
   `3a2d0341dc41` matches the last recorded unreceived revision. TopoMT
   advanced to `a53d9ae71648` with fixed-start escape work, while #206
   supplies no new result for the PFK fpocket stage. Use an explicitly
   received build for the known-state landscape check and a relevant owner
   change or an admitted run for PFK. [LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7) ·
   [AlloMT #88](pending_proposals/landscape_linkage_receiving.md) ·
   [TopoMT #206](https://git.uibcdf.org/MolI/topomt/issues/206)
5. **Return to new methods and simulations with a discriminating test.**
   Use the acceptance criteria from the first comparison to decide which
   additional methods matter, including objectives whose workflows remain
   open. Prefer existing measurements, trajectories and small analytical
   controls while queued GPU work is unresolved. Request a measured
   wall-time budget and a sampling check for a specific observable before
   commissioning dynamics. Benchmark the solvent model at the intended
   size. [Compute budget](simulation_budget.md) ·
   [Slurm and GPU qualification](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/20)
