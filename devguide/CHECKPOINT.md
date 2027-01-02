# AlloMT development checkpoint

## Pause on 2 January 2027

The scientific baseline is
[`38038d8`](https://git.uibcdf.org/MolI/allomt/src/commit/38038d8a907016b7fee7ddee9062e9cfbdc164e6)
on Forgejo `origin/main`. This pause checkpoint updates documentation and
records retained evidence. The source has **119 catalogued public
functions**. The latest kinetic block passed **86 focused tests** in the
shared Python 3.14 development profile. The pause checks have their own
[receipt](validation/pause_checkpoint_20270102.json).

Start with the [offline restart check](#offline-restart-check),
[three first-use cases](getting_started_cases.md), and the
[Cookbook](COOKBOOK.md). Use the [roadmap](ROADMAP.md) for longer-term
questions, the [R22 audit](PROJECT_AUDIT.md) for the earlier baseline, and
the [issue queues](#resume-priorities) for open work.

| Completed work | Result to carry forward | Evidence |
| --- | --- | --- |
| PDZ3–CRIPT route comparison, #100 | Proximity or unit-contact controls lead at all three cutoffs on the 22 matched distal positions per perturbation. Preserve the exact template and assay mismatch when reusing these results. | [Tutorial](pdz3_cript_coupling.md) · [Receipt](validation/pdz3_cript/manifest.json) |
| CAP–cAMP dynamic allostery, #101 | The reported 100-fold stepwise Kd ratio corresponds to a 25-fold intrinsic weakening under the equivalent-site model. Unequal independent sites can reproduce the occupancy curve. NMR distinguishes changes in fast and slow motion. | [Tutorial](cap_camp_cooperativity.md) · [Receipt](validation/cap_camp/manifest.json) |
| Finite ligand and matched binding energetics, #102 | Ligand depletion changes the modeled CAP populations. The two CRIPT assays have a positive entropy penalty and the KKETAV truncation has the opposite entropy sign at the published point estimates. Keep conditions distinct and use the published phosphorylation sign correction. | [Tutorial](cooperativity_energetics.md) · [Receipt](validation/cooperativity_energetics/manifest.json) |
| Binding kinetics and measurement timing, #103 | All 63 complete PDZ3 kinetic cycles reproduce the worksheet coupling. Rate contributions oppose at the points of 22 cycles and none resolves both bounds beyond the declared margin. The M2 results challenge an off-rate-only affinity rule. Calorimetry for PSG was at a different temperature from the phase measurements. | [Tutorial](binding_kinetic_evidence.md) · [Receipt](validation/binding_kinetic_evidence/manifest.json) |

### Resume priorities

| Work | Evidence needed to advance |
| --- | --- |
| Kinetic prediction and time-resolved choice | Receive on/off rates, an independently measured equilibrium Kd and time-resolved replicates for the same construct, ligand, buffer and temperature. Freeze a delay and comparator before scoring withheld traces. Treat the 5 s delay from the tutorial as a constructed result. [Kinetic measurement case](binding_kinetic_evidence.md#choose-a-time-resolved-measurement) |
| Functional prediction and measurement value | Reuse the date-pairing and prior-only or best-single baselines. Seek a fresh functional endpoint with matched controls and independent blocks. Previously evaluated LacI and route outcomes remain controls. [R22 evidence](measurement_value.md) · [Audit priorities](PROJECT_AUDIT.md#recommended-work-order) |
| Distinguish mechanisms using other observables | Receive replicate NMR shifts and matched activity for PKA, composition and absolute activity for the same assembly preparation, or eligible independent disorder traces for CARDS. Choose the case with usable inputs and a comparison that can separate the hypotheses. [Empirical input gates](nmr_functional_validation.md#remaining-gates) · [Assembly and NMR follow-ups](measurement_value.md) |
| Native molecular providers | LandscapeMT `3a2d0341dc41` remains at the unreceived native-import revision. The reviewed TopoMT revision `15d50d7d070c` expanded a separate benchmark. Resume on an executable landscape build or a change relevant to the PFK fpocket handoff. [AlloMT #88](pending_proposals/landscape_linkage_receiving.md) · [LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7) · [TopoMT #206](https://git.uibcdf.org/MolI/topomt/issues/206) |
| Installed package and shared resources | A clean installation, the complete suite and hosted execution still have separate gates. The shared profile imports the editable checkout. A heavy manual run requires the site's admitted turn. [Admission](ADMISSION.md#kinetic-source-and-pause-checkpoint-2027-01-02) · [Forgejo CI](https://git.uibcdf.org/MolI/MolI-git/issues/9) · [Slurm and GPU](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/20) |

Forgejo listed 13 open AlloMT issues at this checkpoint. Use the
[proposal index](pending_proposals/README.md), [bug index](pending_bugs/README.md)
and [live tracker](https://git.uibcdf.org/MolI/allomt/issues) when resuming.
The local bug queue is empty. Completed kinetic and cooperativity
records are in the [archive](archive/README.md).

### Shared files and local workspace

The retained non-Git material is under
`/fast_data_2/MolI/allomt/local_data/`. Verified **193** entries in the
historical SHA-256 ledger and **75** entries from seven case manifests.
The pause receipt records the shared paths and checksums for the
workspace closeout. The checkout keeps source and compact fixtures.
Use the [shared data guide](shared_development_data.md) when accessing this
material from another clone.

## Earlier scientific checkpoints

**2027-01-01 · [R22 second-readout value and bounded activity](measurement_value.md).**
Four public operations and a planning threshold support date-block loss
comparisons, dependence and nuclear cutoff sensitivity, and bounded absolute
assembly compatibility. In the new LacI panel some scenarios improve on the
best single readout across three reserved dates. R21's replay still shows that
a second measurement can worsen its own first forecast. [Execution receipt](validation/measurement_value/README.md)

**2027-01-01 · [R21 paired evidence and shared calibration](paired_evidence.md).**
Four public operations extend CHESCA to separate nuclear cuts, calibrate
joint experiment likelihoods, expose category coverage and check the
simultaneous feasibility of assembly contrasts. Reserved LacI dates now
span all three categories at the low dose. The second planned readout
increases observed loss on that panel. The
[execution receipt](validation/paired_evidence/README.md) records the checks.

**2027-01-01 · [R20 cluster sensitivity and empirical forecasts](evidence_calibration.md).**
Five public operations add complete-linkage clustering, condition deletion,
categorical forecast calibration and scoring, and an assembly contrast check.
PKA has a provisional common axis of 116 eligible residues. LacI verifies one
observed category across the reserved dates. DHFR compares paired masks on
identical contacts with uniform and weighted path cost. The bounded source
checks and provider receiving gates appear in the
[R20 receipt](validation/evidence_calibration/README.md).

**2026-12-31 · [R19 NMR interpretation and dependent evidence](nmr_functional_validation.md).**
Seven new operations complete CHESCA SVD/condition comparisons and add paired
CHESPA uncertainty, sign epistasis, observed conditional updates, Brier partition
and paired route masks. Three published PKA panels are received; assignment
discrepancies withhold cross-construct comparisons. HCN4's 768 scenarios retain
the transition-only shortfall. GRB2 point reversals largely remain unresolved
under bounds, and DHFR double masks are cutoff-sensitive. Tests, standalone
receiving, credits and resource limits are in the [R19 receipt](validation/nmr_functional_validation/README.md).
PFK, LandscapeMT and empirical qualification gates remain open under their owners.

**2026-12-31 · [Predictive evidence and mechanism planning](predictive_planning.md).**
Two public operations now assemble source-checked curated claims and choose
the next affordable measurement by declared hypothesis information. New
GRB2 route/sequence comparisons and paired LacI date blocks retain their
controls and negative outcomes. Q21M alone clears the transfer gain margin.
The site summary covers nine cases with eight complete paired families.
CARDS, LandscapeMT, independent molecular linkage, assembly activity and
PFK mechanics retain explicit dependencies in #93.

**2026-12-31 · [Independent validation cases](independent_validation.md).**
Accession retrieval, paired LacI transfer, an A577I kinetic comparison
and PDZ2 amide route validation now have runnable cases. The new structural
panel completes two paired family comparisons and a PFK detector-only
recovery. CARDS lacks common regime coverage in the selected reporters,
and the GCK estimate lacks independent evolutionary support.

**2026-12-31 · [Five follow-up cases](milestone_validation.md).**
PKLR masking trails unit current in both templates. Hsp90's population
change gives a small held-out prediction benefit. Sabueso acquisition
is reproducible offline and retains a zero-match lookup separately from
curated claims. Geometry leads the mechanical alternatives in the
six-family structural replay. The LandscapeMT consumer checks are
complete. Its live import still requires the native extension.

**2026-12-30 · [Population sensitivity](ensemble_linkage_sensitivity.md).**
[#86](archive/ensemble_linkage_sensitivity.md) bounds linkage on a joint
population segment. The three-state control changes direction when the
previously unvisited state reaches 1/81 of the mass. The interval includes
an internal maximum of 49/24. A [PKLR source review](archive/pklr_interventions.md)
verified the public biochemical workbook for a subsequent intervention comparison.

**2026-12-30 · [Linkage sampling](linkage_sampling.md) and [DHFR communication](dhfr_communication.md).**
[#83](archive/linkage_sampling.md) shows that four confined runs can
agree on a ratio of 0.64 when equilibrium yields 1.94. The
[#84 screen](archive/dhfr_route_screen.md) and [#85 evaluation](archive/dhfr_route_evaluation.md)
found no primary gain from weighted over unit current on the DL121
growth readout. Degree and hops had incomplete coverage.

**2026-12-29 · [Current through competing branches](communication_flow.md).**
[#82](archive/communication_flow.md) adds a single-pair current calculation.
The five-node control ranks the path through 1 first by product while
2 carries 10/19 of the current. Both branches share a final edge with
unit current. Independent molecular discrimination remains open.

**2026-12-29 · [Decision boundaries](decision_boundaries.md).**
The fixes for #77–#81 preserve equal contact frequencies and reciprocal
Kd ratios, reject ambiguous path and exposure order and exclude Boolean
or text correlations. The PDZ2 check covered 255,360 decisions including
discarded pairs. None changed at 0.75. M4, Aurora A and Abl retained
their previous scientific outcomes.

**2026-12-29 · Capability and evidence audit.**
[#76](CAPABILITY_AUDIT.md) maps N01–N13 and P01–P10 to the source at
`bdb29a7`. The [local check](validation/capability_audit/README.md)
exercised all 72 exported functions and reproduced the Abl report.
Five additional controls exposed two numerical decision errors and
three input validation gaps. [Defect reports](archive/README.md) ·
[Proposed priorities](CAPABILITY_AUDIT.md#proposed-work-order)

**2026-12-29 · Three-site linkage and communication paths.**
[#75](three_site_linkage.md) tests a pairwise prediction against seven
analytical cases. Changing only the triply occupied weight can reverse
the AB interaction. Mixing independent conformations gives a three-site
factor of 0.896. The separate [path control](communication_routes.md)
finds different leading routes and distinguishes two sets of frames
with identical edge frequencies. The [Abl replay](ensemble_site_relay_panel.md)
again gives the same four resolved calls for the complete paths and
the shared terminal edge.

**2026-12-29 · PDZ2 variation within each condition.**
[#74](pdz2_contrast.md) compares the same 4,560 pairs across three
splits per starting family. The between-condition difference exceeds
the mean within-condition difference for all six continuous maps
at both signed and absolute scales. This holds for 10 of 24 community
comparisons. The [portable replay](pdz2_contrast.md#reproduce) also
checks 31,752 assignments per family for Lys38–Lys72.

**2026-12-29 · PDZ2 withheld runs and matched perturbations.**
[#72](pdz2_holdout.md) reserves five of ten simulations per system.
Under frozen contacts none of 16 unanimous changes for crystal starts
repeats. NMR starts yield no discovery candidates. With separate
contact sets only Gly19–Arg51 repeats in the weighted NMR comparison.
Doubling stiffness at Val9 produces a larger absolute response than
the matched control in 37 of 80 snapshots at 7 Å and 71 at 8 Å.
The [offline summaries](pdz2_holdout.md#reproduce) require only Python.

**2026-12-28 · PDZ2 motion networks.**
[#71](pdz2_motion.md) compares 40 trajectory correlations with
two GNM snapshots per run at each cutoff. Lys38 and Lys72 correlate
positively in 30 runs. Every two-snapshot GNM mean is negative.
The lysines stay in separate communities in all 20 maps. All seven
unanimous pair changes shared by the two starting families reverse
direction. The [replay](pdz2_motion.md#reproduce) includes a Python-only
comparison and a separate reconstruction of communities from saved edges.

**2026-12-28 · PDZ2 trajectory sampling.**
[#70](pdz2_sampling.md) verifies ten runs per archived trajectory
and all 72,000 frames. The peptide condition has a shorter mean
Lys38–Lys72 Cα distance for both starting families. For crystal
starts, omitting one peptide run reverses the NZ contrast.
The [offline command](pdz2_sampling.md#reproduce) uses the saved blocks.
Equilibrium remains unresolved.

**2026-12-28 · Stiffness across conformations.**
[#69](conformer_stiffness.md) follows fixed atom pairs even when
community membership stays unchanged. On doubling the Val9 spring
weights in 7QCY, 28 of 40 models showed a positive change in the
Lys38–Lys72 correlation at each cutoff. Only 17 increased at both.
The [test cases](conformer_stiffness.md#test-cases) include all 20
saved villin frames, four Trp-cage models and both PDZ2 entries.

**2026-12-28 · Local stiffness.**
[#68](violin_stiffness.md) scales existing springs around one residue
and compares the resulting communities at fixed contact topology.
On the saved villin geometry, Leu42 and Ser43 join after either doubling
the weights at Phe58 or halving them at Lys70. Their correlation decreases
in the first case and increases in the second. The
[example](../examples/scan_violin_stiffness.py) includes a separate
check of perturbation magnitude.

**2026-12-28 · Community stability.**
[#67](violin_consensus.md) separates changes in setting, edge order
and replicate in controlled examples. On the same villin frame,
26 changes agree across both tie orders. The contact control shares
14 of them and stays unchanged for the remaining 12. The frame cannot
measure replicate variation. Run the constructed controls with
`PYTHONPATH=src python -B examples/assess_violin_consensus.py`.

**2026-12-28 · Communities of motion.**
[#66](violin_communities.md) changes eight pair memberships at fixed
contacts in a six-node control. A single villin frame at two GNM
cutoffs retains five communities. Reversing the edge tie order changes
the number of affected pairs from 46 to 89. This measures sensitivity
to analysis settings. Run the synthetic controls with NetworkX using
`PYTHONPATH=src python -B examples/compare_violin_communities.py --tie-break both`.

**2026-12-27 · Sequence covariation.**
In [#65](site_coevolution.md) oversampling a row induces 0.0925 bits
between independent labels. Sequence weighting restores zero in this
control. A different lineage effect survives background correction.
Run `PYTHONPATH=src python -B -S examples/compare_site_coevolution.py`.
The [violin model review](research/violin_model.md) covers the PKA
community studies and what would be needed for a dynamic comparison.

**2026-12-27 · CARDS sampling.**
[#64](cards_sampling.md) distinguishes two six-trajectory controls
with SS of zero and DD of one. The whole-trajectory permutation tails
are 1/720 for the matched pauses and 720/720 for a common schedule.
Moving one pause gives a bootstrap standard deviation of 0.1772.
Run `PYTHONPATH=src python -B -S examples/check_cards_sampling.py`.

**2026-12-27 · Structural and dynamic coupling.**
[#63](cards.md) isolates four CARDS correlations with analytical
traces. Synchronizing bursts changes the normalized disorder term
from zero to one while leaving the structural correlation at zero.
The [pentalanine replay](cards.md#saved-pentalanine-replay) verifies
MolSysMT geometry and coverage. Neither tested core width yields a pair
with two varying dynamic labels. Run
`PYTHONPATH=src python -B -S examples/compare_cards.py`.

**2026-12-27 · Sampling limits.**
The [#62 study](reporter_sampling.md) finds a mean apparent increase
of 0.041 bits at common weights under independence when state counts
change from (16, 16) to (28, 4). Declare `required_driver_states` to
detect states missed by both arms. Six pairs first permit a two-sided
5% rejection in the exact paired test. Its power depends on the effect.
Run `PYTHONPATH=src python -B -S examples/check_reporter_sampling.py`.

**2026-12-27 · Reporter dependence.**
In [#61](reporter_dependence.md) the two reporters can appear independent
when pooled and share one bit within states. Reweighting also removes a
half-bit change caused entirely by redistribution. The six-pair control
checks two different permutation tests. Run
`PYTHONPATH=src python -B -S examples/compare_reporter_dependence.py`.

**2026-12-27 · Method credit.**
The [#60 review](archive/historical_credit.md) covers the 60 operations
exported at `fcd67c1`. It extends credit to overlap, rank aggregation
and epistasis and distinguishes these criteria from measurement sources.
[#59](scientific_credit.md) adds offline references and optional Ackredit
recording for the comparisons below, thermodynamic linkage and weighted
paths. Use `PYTHONPATH=src python -B examples/cite_methods.py --bibtex --aurora`
to export the five references used in the example.

**2026-12-27 · Comparing methods across mechanisms.**
The [#58 comparison](two_state_exchange.md) separates a stationary
population shift from a change in relaxation time. Quadrupling both
rates keeps 25% in B at equilibrium. Starting in A gives 10.94 percentage
points more in B after 173 ms. The Aurora A replay checks consistency
because its exit rates depend on equilibrium estimates. Run
`PYTHONPATH=src python -B -S examples/compare_two_state_exchange.py --aurora`.

The [#56 decomposition](reporter_fluctuations.md) separates a population
shift, altered within-state fluctuations and changes in state means.
The same marginal variance can arise from all three. Opposite effects
can cancel. Run `PYTHONPATH=src python -B -S examples/compare_reporter_fluctuations.py`.
[GPU scheduling](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/20)
remains with Infrastructure. These analytical checks run offline.

The [#55 equilibrium forecast](ensemble_linkage.md) gives three possible
binding outcomes for the same population shift. The five analytical
controls distinguish this change from faster exchange, larger fluctuations
and a remote mechanical response. Replay them with
`PYTHONPATH=src python -B -S examples/compare_mechanism_controls.py`.

The [#54 audit](METHOD_AUDIT.md) sets out the capabilities, gaps and
five diagnostic controls behind the [revised priorities](ROADMAP.md#current-scientific-priorities).
[Short CPU timings](simulation_budget.md) favor saved trajectories and
small analytical tests. LandscapeMT has explicit basin estimation in
source. Its native extension still needs a built environment for the
consumer check.

**Previous mechanical results.**
The [second reinforcement](trace_control.md) matches the added
stiffness trace of the relaxed ligand. It reduces the displacement
gap at SBD2 319–392 and increases it at HiSiaP 58–134 and SBD2
369–451 across all settings. The [#53 receipt](validation/trace_control_execution.json)
records the checks on both controls and the original projections.
All three reporters remain below the width gain margin.

The [three remote reporters](ligand_response.md) capture less than
1% of the squared displacement difference between models along
their measured directions. The [#52 receipt](validation/ligand_response_execution.json)
records 220 comparisons and verification of the relaxed response.
In SBD2, terminal coverage strongly affects the size of the reference
response over all loads.

The [exhaustive comparison](remote_pairs.md) rules out reaching the
required gain over reinforcement at both cutoffs for all 25,431 remote
pairs in the two primary maps. The [#51 receipt](validation/remote_pairs_execution.json)
identifies the retained table and the checks against the earlier
reporters and controls.

Three [distant reporters](remote_reporters.md) respond more strongly
than their matched controls at the median. Explicit ligand and local
reinforcement predictions are too close to reach the required gain
for any observation. The [#50 receipt](validation/remote_reporters_execution.json)
records both coordinate choices, the controls and the checks.
Experimental outcomes remain masked.

The [SthK screen](sthk.md) found direct springs from Ser361 to
cAMP in all 30 observed copies. The unoccupied references also
lack Val416. The backup adenylate kinase pair has a direct edge
at Ala203. The [#49 receipt](validation/sthk_execution.json)
records both exclusions and two MBP geometry controls. No new
experimental outcome was needed.

For Ru, the [published label distributions](mbp_covariance.md) improve
the mean shift but still predict narrowing. With the earlier mechanical
ratios, a correlation between the two contributions would have to
increase upon binding. The data allow either sign in the bound state.
The [#48 receipt](validation/mbp_covariance_execution.json) records the
figure checks and the bounds. The iron efficiency alone leaves the
label width undetermined.

The [two-link label model](mbp_labels.md) predicts a larger mean
separation and a narrower distribution in the primary setting.
Allowing the orientations to change between states softens the
narrowing. Adding maltose at fixed coordinates blocks no positions.
The [#47 receipt](validation/mbp_labels_execution.json) covers the
ten settings and the combination with the earlier mechanical predictions.

The [forecast](mbp_probe.md) predicted width ratios of 1.04 and
1.13 for the same pair at two network cutoffs. The plotted ratios were
about 1.92 and 1.79 with two acceptor chemistries. Even a perfect
observation for the explicit model could not produce the planned gain
over both simpler models. Use the [gain bound](partner_comparisons.md#check-the-attainable-gain)
before reading another held-out response. The
[#46 receipt](validation/mbp_probe_execution.json) separates the
protocol, forecast and subsequent figure readings.

In [human A2A](a2a_minigs.md), mini-Gs changes the measured NECA
affinity at a spatially separate site. In both copies the decrease
in projected variance fell below the median for matched pairs. The
[#45 receipt](validation/a2a_minigs_execution.json) covers the original
structures and the comparison with and without mobile NECA.
The [partner guide](partner_comparisons.md) summarises the four calibrations.

In [maltose-binding protein](mbp_maltose.md), explicit maltose reduced
the projected distance variance more than at matched pairs. It did
not consistently improve agreement with the experimental widths over
the two simpler models. The antibody and sugar share one receptor
contact, Met330. The [#44 receipt](validation/mbp_maltose_execution.json)
records both measurements and the controls.

The [PDZ3 study](pdz3_partner.md) found that matching peptide atoms accounted
for the sensitivity of the complex contrast to atom coverage. The sign
of the peptide contribution depended on the loop coordinates and the
peptide atoms included. An independent remote reporter is still needed.
The [#43 receipt](validation/pdz3_partner_execution.json) records the
binding and mechanical contrasts separately.

Explicit TPX2 reduced the modelled fluctuation at the Aurora A reporter less than at
most matched pairs. The [peptide comparison](aurora_a_partner.md) gives
the negative result and the [provider examples](ECOSYSTEM.md#aurora-a-and-tpx2)
show how to inspect the structures. The [#41 receipt](validation/aurora_a_partner_execution.json)
records source revisions, tests and the verified input files.

Keep one hit per side as the default when [interface recovery](interface_site_recovery.md)
is requested. Across [three contact distances](interface_distance.md)
no hemoglobin pocket recovered both sides. In transthyretin, the
[75% recall rule](subunit_recall.md) moved the winner from rank three
to four across [all four ligand positions](tafamidis_poses.md) only at
4 Å. Every [complete protein change](ttr_protein_alternates.md) preserved
that result. At 3.5 Å Ser117 could leave just two reference residues.
At 4.5 Å Met13 could create a tie across the top-three cutoff.
The proposed study of paired replicates still needs a suitable dataset
and a decision criterion.

The [#42 receipt](validation/ttr_protein_alternates_execution.json)
identifies the replay source, assemblies and checks. The earlier
[#36 checkpoint](archive/post_pilot_checkpoint.md) tested
[`a2af8ce`](https://git.uibcdf.org/MolI/allomt/src/commit/a2af8ce93809be37d9e2e95414d2c06001748395).
To see later commits in a full checkout, run `git log --oneline a2af8ce..HEAD`.
Compare the [pending proposals](pending_proposals/README.md) and
[bug queue](pending_bugs/README.md) with the
[internal tracker](https://git.uibcdf.org/MolI/allomt/issues) for new work.

## Resume with a concrete study

Use the [pause priorities](#resume-priorities) to select the next increment.
The rows below preserve the specific entry points for earlier studies.

| Work and status | First action | Decision to record |
| --- | --- | --- |
| [#55 · Analytical controls complete](ensemble_linkage.md) | Run the [optional check](ensemble_linkage.md#landscapemt-handoff) with a built LandscapeMT. | Verify mapped and unassigned samples before testing joint uncertainty on an analytical landscape. |
| [#62 · Sampling controls](reporter_sampling.md) complete | Follow [LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7) for equilibrium diagnostics. | Check reference agreement, incomplete coverage and sensitivity to independent starts. |
| [#63 · CARDS](cards.md) verified on controls | Identify independent segments with repeated switches between both dynamic regimes. | Check variation on common frames and stability across replicas before scoring a condition contrast. |
| [#64 · CARDS sampling](cards_sampling.md) verified on controls | Specify a pair, term, sampling interval and matching assumptions before looking at molecular scores. | Verify independent replicates, coverage after resampling and sensitivity to cadence. |
| [#65 · Sequence covariation](site_coevolution.md) verified on controls | Keep evolutionary and [community evidence](research/violin_model.md) separate. | Compare against independent functional outcomes and check shared ancestry and spatial proximity. |
| [#66 · Violin model](violin_communities.md) checked on controls and one GNM geometry | Fix node identities, contact criteria and tie rules before testing matched conditions. | Compare changes across independent replicas and contact controls before attributing differences to a perturbation. |
| [#67 · Community stability](violin_consensus.md) checked on crossed controls and one GNM geometry | Select matched, independently sampled replicates with common node axes. | Check coverage, disagreement within each condition and the direction of paired changes against a functional readout. |
| [#68 · Local stiffness](violin_stiffness.md) checked on a three-node path and one GNM geometry | Specify intervention strengths and reporter pairs before examining the contrast. | Check signed correlations, shared endpoints and sensitivity to perturbation size before interpreting a change in membership. |
| [#69 · Fixed reporters](conformer_stiffness.md) and [#70 · Trajectory sampling](pdz2_sampling.md) checked on PDZ2 | Preserve the input checks, run boundaries and distinct starting families in [#71](pdz2_motion.md). | Keep the opposite Cα distance shifts in the NMR deposits and simulations in view. |
| [#71 · PDZ2 motion](pdz2_motion.md), [#72 · Withheld runs](pdz2_holdout.md) and [#74 · Balanced splits](pdz2_contrast.md) checked on 40 runs | Retain signed motion for descriptive comparisons. Defer residue ranking. | Revisit with independent functional data. |
| [#75 · Three-site linkage](three_site_linkage.md) and [competing paths](communication_routes.md) checked on controls | Look for site-resolved occupancies and a held-out conditional cycle. For paths, freeze alternatives before testing independent observations. | Record the gain over a pairwise model or a shared relay for the corresponding observable. |
| [#82 · Pair-specific currents](communication_flow.md) checked on controls | Specify a remote observation independent of the scored contacts and a replicate split. | Compare intermediates nominated by flow, path ranking and masking to proximity, degree and the shared contact at matched coverage. |
| [#41 · Paused](pending_proposals/aurora_a_partner.md#r15-pause) | Preserve the [two controls](trace_control.md#reproduction), panels and experimental mask. | Resume with a discriminating observable or independent evidence. |
| [#42 · Protein comparison complete](archive/ttr_protein_alternates.md) | [Replay the 24 changes](ttr_protein_alternates.md#reproduce) against the four ligand positions. | For interface recovery, report the reference size per side and any tie spanning the rank cutoff. |
| [#3 · Continuing design discussion](https://git.uibcdf.org/MolI/allomt/issues/3) | For the proposed uncertainty study, look for experiment identifiers linking the four observations within each independent replicate. | Specify the endpoint, the acceptable error and the smallest useful gain over the control before scoring. [Open question Q02](DESIGN_QUESTIONS.md#q02--functional-reference-and-modulation-direction) |
| [#4 · UI review overdue](https://git.uibcdf.org/MolI/allomt/issues/4) | Diego's December 15 review date has passed. Check Announcements and Ideas formats and the General and Ideas forms while signed in. | Record what rendered in #4 and update the [catalog follow-up](discussions.md#observation-limits-and-remaining-receiving). |
| [#1 · Partial](https://git.uibcdf.org/MolI/allomt/issues/1) | Maintainers and hosting owners follow the [admission record](ADMISSION.md) and [MolI-git #9](https://git.uibcdf.org/MolI/MolI-git/issues/9). | Verify runner availability, policy execution, protection and shared environment evidence separately. |

For **site recovery**, score ROAD and Q-BioLiP separately.
[`evaluate_site_recovery`](../src/allomt/site_recovery.py) treats mappings
supplied together as equivalent. With subunit exchange permitted on
TcTIM, whole-site Jaccard selects POC-5, third by functional PRS.
Supplying `required_subunits` selects POC-1, first by geometry. Keep
each criterion and recall floor in a separate panel summary.
The [resource review](site_recovery_references.md#resource-decisions)
records access and training overlap constraints.

For **paired replicates**, each experiment needs observations with and
without the probe in both the source and target preparations. The
[NTSR1 example](../examples/replay_ntsr1_paired_functional.py) shows how
to keep experiment identifiers, but has only three arms.
The [seven comparisons](response_transfer_panel.md) contain summary
statistics. Neither supplies the complete paired observations needed to
estimate the uncertainty of the gain. A candidate measure is the control
error minus the transfer error on the same observations. The study design,
minimum gain and method for estimating uncertainty remain open.

## What changed since December 5

The [capability guide](CAPABILITIES.md) and [cookbook](COOKBOOK.md) contain
the maintained inventory. The table below records selected follow-ups
to the December 5 baseline. Use the
[component boundaries](COMPONENT_RESPONSIBILITIES.md) when a case needs
structural, binding or state data from another package.

| Evidence | What to carry forward |
| --- | --- |
| Audit fixes [#27](archive/ensemble_weight_precision.md), [#28](archive/ensemble_pose_identity.md), [#29](archive/frozen_dose_objectives.md) | Weight rescaling preserves route and site decisions. Full coverage remains strict. Pose evidence keeps its frame and site. Dose objectives stay frozen after scoring. |
| [Aurora A pilot](aurora_a_tpx2_pilot.md) | The TPX2 shift predicted 87% active loop against 86% observed and 77% for the control. This result concerns one reporter. |
| [Two further forecasts](aurora_a_transfer_validation.md) | Both improved on their controls. The DFG-in error was 11 percentage points against a limit of 5. The FRET distance error was 2 Å against a limit of 1 Å. |
| [Catalytic rates](aurora_a_response_scales.md) and [response scales](response_scales.md) | The additive rule came closest in both rate assays and exceeded the 1.5-fold error limit in each. The later ATP analysis was exploratory. Use `compare_response_scales` to distinguish assay compatibility, prediction error and sensitivity to input ranges. |
| [M4, mGluR2 and PKM2](response_transfer_panel.md) | Four of seven cases had at least one transfer that beat the control and met its point limit. Of the five passing predictions, four had error ranges crossing the limit and one had undefined odds over its input range. |

The studies used published observations and exploratory tolerances.
Shared controls limit independence. These comparisons do not establish a
general predictor, a molecular mechanism or a confidence level for the gain.
[Design discussion through R14](DESIGN_DISCUSSION.md#r14--effects-across-assay-backgrounds-2026-12-14)

## Offline restart check

Run from the repository root in Bash with Python 3.14. The current
check uses the checkout and the standard library. It verifies the
CAP ratio, the PDZ3 entropy sign control, the reported M2 count and the
kinetic planner's choice. Set `ALLOMT_MILESTONE_DATA` to the
[shared root](shared_development_data.md#shared-data-root-on-ixtlilton)
to replay the pinned PDZ3 workbook as well.

```bash
PYTHONPATH=src python -B -S - <<'PY'
import json
import math
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

with TemporaryDirectory() as work:
    def replay(script, *inputs):
        path = Path(work) / f"{script}.json"
        subprocess.run(
            [sys.executable, "-B", "-S", f"examples/{script}.py", *inputs,
             "--output", str(path)],
            check=True,
        )
        return json.loads(path.read_bytes())

    binding = replay("replay_cooperativity_and_energetics")
    assert math.isclose(binding["cap"]["sequential_coupling"]["association_factor"], 0.04)
    ptyr = binding["pdz3"]["tyr397_phosphorylation_cript_7mer"]
    assert ptyr["contrast"]["point_closure_within_tolerance"] == [True, True]
    assert ptyr["reversed_entropy_sign_control"]["point_closure_within_tolerance"] == [False, False]
    kinetics = replay("replay_binding_kinetic_controls")
    assert kinetics["m2"]["contradiction_count"] == 14
    assert kinetics["measurement_choice"]["plan"]["selected_measurement_id"] == "washout_5s"
    print("CAP, PDZ3 energetics and kinetic controls OK")

    shared = os.environ.get("ALLOMT_MILESTONE_DATA")
    if shared:
        workbook = Path(shared) / "references/pdz3-cript/pnas.2007201117.sd01.xlsx"
        cycles = replay("replay_pdz3_kinetic_cycles", str(workbook))
        assert [cycles["summary"][probe]["complete"] for probe in ("P-3", "P-2")] == [32, 31]
        print("PDZ3 kinetic cycles OK")
PY
```

### Historical response-transfer replay

This check uses
the checkout's `src` and the versioned summaries. It disables site packages,
writes reports to a temporary directory and checks the [recorded hashes](validation/response_transfer_panel_execution.json).
Expect `forecast OK` and `scored OK`.

```bash
PYTHONPATH=src python -B -S - <<'PY'
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

receipt = Path("devguide/validation/response_transfer_panel_execution.json")
expected = json.loads(receipt.read_bytes())["reports"]
script = "examples/replay_response_transfer_panel.py"
with TemporaryDirectory() as work:
    for name, flags in [("forecast", []), ("scored", ["--score"])]:
        report = Path(work) / f"{name}.json"
        subprocess.run([sys.executable, "-B", "-S", script, report, *flags], check=True)
        digest = hashlib.sha256(report.read_bytes()).hexdigest()
        if digest != expected[f"{name}_sha256"]:
            raise SystemExit(f"{name} differs from the recorded report")
        print(name, "OK")
PY
```

### Bounded development checks

Use the [development environment](../README.md#development). The
Ixtlilton checks use Linux x86-64, `MolI_dev@3.14` and Python 3.14.10.
The site coordinates the complete suite separately.

```bash
python -B devtools/devguide_index.py --check
ruff check --no-cache .
ruff format --check --no-cache .
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_reporting_protocol.py
```

The earlier ordinary run at `a2af8ce` passed 407 tests and skipped the [3LKF integration test](../tests/test_elastnetmt_3lkf_handoff.py).
That check needs [provider sources and fixtures](METHODS_AND_TOOLS.md#receiving-fixed-3lkf-pocket-rankings).
See the [verification record](archive/post_pilot_checkpoint.md) for the
separate provider run and the eight reproduced reports. For structural
examples, check the [shared input inventory](shared_development_data.md)
before interpreting differences between machines.

## Publication and earlier checkpoints

On December 26, Forgejo reported [CI cancelled](https://git.uibcdf.org/MolI/allomt/actions/runs/164)
and [policy failed](https://git.uibcdf.org/MolI/allomt/actions/runs/165)
for `a2af8ce`. Local tests leave those gates open. The source tag
[`0.1.0`](https://git.uibcdf.org/MolI/allomt/issues/5) predates the pilot.

The [December 5 checkpoint](https://git.uibcdf.org/MolI/allomt/src/commit/474b39fa7881d54bdcf1b893df214565247c3edc/devguide/CHECKPOINT.md)
and its [closing report](archive/pre_pilot_checkpoint.md) preserve the
pre-pilot evidence. To read the snapshot offline in a full clone, run
`git show 474b39f:devguide/CHECKPOINT.md`. The [November pause](https://git.uibcdf.org/MolI/allomt/src/commit/0689a9f1a00bf57fbe646d15fa4556d530686cee/devguide/CHECKPOINT.md)
also remains in the history of `main`.
