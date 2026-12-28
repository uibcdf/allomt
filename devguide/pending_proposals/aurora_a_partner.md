---
summary: Test whether an explicit mobile partner helps explain a remote functional response.
issue: MolI/allomt#41
status: partial
opened: 2026-12-26
closed:
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_aurora_a_partner.py
normative: devguide/aurora_a_partner.md
blocked_by: []
supersedes: []
---

# Partner effects on a distant reporter

## Peptide calibration fixed before mechanical evaluation

[AlloMT #41](https://git.uibcdf.org/MolI/allomt/issues/41) asks about
small molecules, peptides and protein partners separately. Start with
the TPX2 peptide in Aurora A. Use the [protocol](../validation/aurora_a_partner_protocol.json).
We inspected the structures, interface and published trends to choose
this example. Reserve an independent measurement for any prediction.

Use the common observed residues of chain A in [1OL7](https://www.rcsb.org/structure/1OL7)
and [1OL5](https://www.rcsb.org/structure/1OL5). Both entries contain ADP
and two phosphothreonines. Keep the deposited chemistry and use only the
specified Cα nodes. Omit all nonpolymer species. Include the two resolved
segments of TPX2 without building missing atoms or forcing a link across
the gap. Compare A, B, I and C as defined in the protocol. A is free
of TPX2. Geometry, crystal environment and other differences can all
contribute to B minus A. Only C minus B isolates adding mobile nodes.

Use [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)
for scalar GNM, with all positive modes and one translation removed.
Measure relative mean-square displacement of Leu225 and Ser284. The
[Ruff et al. reporter](https://doi.org/10.7554/eLife.32766) motivates
a decrease. Its labelled distance distribution includes dye and ensemble
effects. The crystal structures and reporter constructs differ. Also
report the [pilot](../aurora_a_tpx2_pilot.md) positions Lys224 and
Ser283. Exclude a pair from remote interpretation if either endpoint
contacts the peptide by the heavy-atom rule or the current network.
Never convert this observable to a population, rate or binding energy.

## Comparators and checks

Use the unit-weight cross contacts of C to define the footprint on B.
In I spread their total weight evenly over the existing receptor edges
with both endpoints in that footprint. This comparator has the same
added weight budget without any peptide degrees of freedom. Repeat C
at half and double interface weights. Leave all internal springs fixed.
Report C minus A, B minus A, C minus B and I minus B.

Match controls in B before scoring. Exclude residues within four sequence
positions of either primary endpoint and those contacting TPX2 by the
heavy-atom or largest network cutoff. Rank ordered pairs by the sum of
squared errors in the three distance descriptors in the protocol, then
by residue numbers. Keep at most ten pairs with no reused endpoints,
each descriptor within 5 Å. Use these same pairs at both cutoffs.
Require at least five. Compare fractional decreases from B using the
strict rule in the protocol with its numerical tolerance. A smaller
fluctuation alone is expected when adding springs. The median comparison
is descriptive. Report A to B, A to I and A to C directions separately.

Retain maps, interface support by segment, raw diagonals, relaxed
receptor diagonals and pair values. Check receptor contact identity,
one zero mode, full versus relaxed pair agreement and permuted identities.
Reproduce the [pendant and bridge controls](https://git.uibcdf.org/MolI/allomt/issues/41#issuecomment-16850).
Reject mismatched maps or units. A missing state or failed check cannot
support a decision. Preserve negative comparisons. Require a portable
replay and tests. Leave broader partner classes and independent functional
validation open under #41.

## Peptide result on 26 December 2026

The [Aurora A comparison](../aurora_a_partner.md) failed the mechanical
criterion. The fractional decrease at Leu225 and Ser284 was smaller than
the median over ten matched pairs at both cutoffs and all three interface
weights. Implicit reinforcement gave a larger decrease at 10 Å. At the
same cutoff, Ser283 in the pilot pair contacted Lys39 of TPX2 directly.
Changes between the two crystal geometries outweighed the decrease
from adding mobile TPX2. The [receipt](../validation/aurora_a_partner_execution.json)
and [regression tests](../../tests/test_aurora_a_partner.py) retain both
results and their controls.

Independent functional support remains undetermined. A compatible
experiment would need the same chemistry, construct and reporter model.
Keep the [provider boundaries](../ECOSYSTEM.md#aurora-a-and-tpx2) and
retain this negative example when extending the comparison. Specify the
maps, controls and observables separately for a small ligand and a protein
partner. A change in reporter, resolution or protocol on these structures
would be exploratory.

## PDZ3 mutation comparison on 26 December 2026

The [#43 calibration](../pdz3_partner.md) separates double-mutant
contrasts for two measured peptide affinities from a mechanical cycle
available for T-2F. The sign in the complex survived the two loop and
four coverage choices. The sign after subtracting the receptor alone
depended on those choices. Both substituted sites overlap the readout
and residue 372 contacts the peptide in every observed complex. Require
independent remote evidence before drawing a functional conclusion.
The [archived record](../archive/pdz3_partner.md) closes the calibration.
The other partner classes and independent testing remain open here.

## Small ligand on 26 December 2026

In the [MBP and maltose comparison](../mbp_maltose.md), the mobile sugar
decreased the projected variance more than at matched pairs. The width
error failed the comparison with the two simpler models over the range
of reported errors. MCS2 bound more tightly in maltose, but its epitope
shared Met330 with the sugar footprint. The [#44 report](../archive/mbp_maltose.md)
closes this calibration. The antibody supplied the observed interface.
An explicit protein intervention and an independent functional prediction
remain open here.

## Protein partner on 26 December 2026

The [A2A study](../a2a_minigs.md) completes the protein calibration.
Mini-Gs and NECA have no direct contacts or shared receptor residues
in either observed copy. The competition assay shows higher NECA
affinity with mini-Gs. Both distance responses fall below the matched
medians in all 40 comparisons. The [#45 record](../archive/a2a_minigs.md)
closes that study. The [comparison guide](../partner_comparisons.md)
summarises the three partner classes. Independent prediction remains
open under #41. A suitable experiment would measure distance
distributions in matched constructs with and without the partner.

## Held-out probes on 26 December 2026

The [#46 study](../mbp_probe.md) committed a prediction before inspecting
the measured widths for a new probe pair with two chelates. It recovered
the direction of broadening and underestimated its magnitude. The planned
minimum improvement was impossible even before reading the data.
The [archived record](../archive/mbp_probe.md) closes this comparison.
For the next case, examine how a change of label configuration affects
the measurement. Check the predicted separation from the baselines
before inspecting outcomes. Transfer to a new protein remains open.

## Probe geometry on 26 December 2026

The [#47 diagnostic](../mbp_labels.md) compared identical local angles
with state-dependent access, explicitly screened all 23 sugar atoms
and measured mean shifts as well as widths. Its largest width ratio
from probe motion was 1.025. Combining with the previous mechanical
predictions cannot exceed 1.138 under independent additive variance.
The [archived report](../archive/mbp_labels.md) closes this experiment.
Check a chemistry-specific distribution for each metal complex on
MBP. Reserve [SthK](https://elifesciences.org/articles/106892) for
eligibility screening with measurements masked. Construct match and
remote reporter suitability remain open.

## Chemistry and covariance on 27 December 2026

The [#48 analysis](../mbp_covariance.md) checks published chiLife
curves against the predicted transfer efficiencies. The Ru widths
would require the correlation between additive label and backbone
contributions to increase after binding. Both correlations could
be negative. The [archived record](../archive/mbp_covariance.md)
retains the limits of this interpretation. The Fe efficiency does
not determine its distance distribution. Look for matched joint
observations, check the mapping to reported widths and keep outcomes
masked during independent system selection.

## SthK eligibility on 27 December 2026

The [#49 screen](../sthk.md) excluded the SthK pair at both cutoffs.
All 30 observed Ser361 anchors connect directly to cAMP. The backup
adenylate kinase pair also has a direct spring. The [archive](../archive/sthk.md)
records the negative decision. No prediction or outcome extraction
followed. For another protein, check both positions in a matched
unoccupied reference and clearance against all occupied sites. Verify
which widths the experiment estimates independently before selecting
a reporter. The MBP chemistry and covariance questions remain open.

## Remote reporter comparison on 27 December 2026

The [#50 calculation](../remote_reporters.md) identified three
distant reporters across HiSiaP and SBD2. All three beat the
matched median. The explicit ligand and implicit reinforcement
models are too close for any observation to meet the required
gain. The [archived report](../archive/remote_reporters.md)
preserves the six decisions and the assembly limitation. Keep the
experimental values masked. Next check whether a different pair
could meet the margin at both cutoffs on these structures before
selecting another measurement.

## All remote pairs on 27 December 2026

The [#51 scan](../remote_pairs.md) excluded all 16,653 HiSiaP
and 8,778 SBD2 primary pairs by the necessary gain bound against
reinforcement. The [archive](../archive/remote_pairs.md) records
the result and checks on the common spans. The next question is
whether the two receptor models respond similarly to the same
perturbations beyond the measured directions. Compare the response
after explicit ligand relaxation with that after local reinforcement.
Keep the six earlier decisions and the outcome mask.

## Ligand relaxation and receptor response on 27 December 2026

The [#52 comparison](../ligand_response.md) found a gap between
the displacement fields of 7.54% to 10.25% relative to the receptor
alone under the three reporter loads. Their distance directions
capture less than 1% of the squared gap. The
[archive](../archive/ligand_response.md) records the common receptor
frame and the checks against #50. For SBD2 the overall scale depends
on the three terminal positions, so keep both spans.

The existing reinforcement matches the total cross-spring weight.
It adds more than twice as much to the receptor stiffness trace
as the relaxed ligand. Next compare a second control matched on
the trace increment. Retain the old control, the fixed reporters
and the mask. Compare the magnitude and direction of each response
change before proposing a new measurement.

## Matching added stiffness on 27 December 2026

The [#53 control](../trace_control.md) matches the added receptor
stiffness trace without fitting to the reporters. Across all maps
the gap shrinks at SBD2 319–392 and grows at HiSiaP 58–134 and
SBD2 369–451. Every reporter still falls below the original width
gain margin. The [archive](../archive/trace_control.md) records the
comparison. Keep the outcomes masked.

One remaining question concerns placement. Define a control with the same
total added trace on the same edges, using local contributions of
the relaxed ligand to vary the spring increments. Specify the
allocation and a comparison for the placement before evaluating
responses. Retain both uniform controls and the same panels.

## R15 pause

On 27 December 2026 [#54](../METHOD_AUDIT.md) moved the priority to
independent mechanisms. Keep #41 partial and preserve the experimental
mask. Revisit placement when a different observable, a new hypothesis
with separable predictions or independent evidence justifies another
comparison. Freeze the decision and controls before looking at outcomes.
