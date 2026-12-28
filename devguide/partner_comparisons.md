# How to assess the effect of a binding partner

The [partner studies](https://git.uibcdf.org/MolI/allomt/issues/41)
ask when an explicit partner helps explain a response elsewhere in the
receptor. Score spatial separation, mechanical specificity and experimental
agreement separately. Each can be measured while the others remain open.

| Calibration | What the comparison shows | What to check in a new case |
| --- | --- | --- |
| [Aurora A and TPX2](aurora_a_partner.md) | Most matched pairs respond more strongly than the loop reporter. A nearby reporter acquires a direct spring at the larger cutoff. | Check both endpoints at every cutoff and select controls before calculating the response. |
| [PDZ3 and T-2F](pdz3_partner.md) | The sign assigned to the peptide depends on atom coverage and the wild-type loop coordinates. | Preserve observed atoms as well as the matched subset. Repeat across coordinate alternatives. |
| [MBP and maltose](mbp_maltose.md) | The response exceeds the matched median. The estimated narrowing fails the experimental comparison over the width uncertainty range. MCS2 shares Met330 with the sugar. | Check agreement across the measurement range. Inspect shared receptor residues even when the partners never touch. |
| [A2A and mini-Gs](a2a_minigs.md) | The agonist site is spatially separate. Affinity changes, yet the model gives a smaller variance reduction there than at matched pairs. | A measured binding effect can motivate a distance experiment. It cannot validate a prediction of the distance distribution. |

## Select the contrast

1. **Define the intervention and observable.** Record the construct,
   bound species, dose, reporter atoms and assay conditions in each
   state. Identify which results have already been seen. Reserve a
   separate dataset for prediction.
2. **Map the observed system.** Use MolSysMT to recover molecular
   identities and BindingMT to measure contacts. Test for direct
   partner contacts and shared receptor positions on each observed
   assembly before matching maps. Mark incomplete coverage. Then
   check whether the network directly joins the intervention to either
   end of the reporter.
3. **Separate changes in the model.** Compare independently observed
   coordinates with the receptor extracted from the complex. At fixed
   coordinates, compare adding mobile nodes with simply reinforcing
   existing receptor contacts. Keep other bound species consistent in
   each contrast. The [MBP and A2A helper](../examples/_partner_mechanics.py)
   checks graph identity, cross-edge weights and the implicit weight
   budget using ElastNetMT. Its comparison is specific to these
   anisotropic networks.
4. **Ask how unusual the response is.** Match control pairs on
   separation and distance to the intervention. Record excluded
   endpoints, the minimum number of matches, the effect direction,
   thresholds and the treatment of ties before scoring. Keep the
   control identities fixed for sensitivity checks. Matched pairs and
   crystal copies share data and cannot stand in for experimental
   replicates.
5. **Test agreement on a compatible scale.** A projected variance
   ratio gives a model width ratio after taking its square root.
   Comparing that ratio to labelled distances requires an explicit
   mapping from protein motion to probe motion. A change in binding
   affinity, activity or state population needs a model for that
   observable and its own controls.

## Check multimeric reporters

In a multimer, separate the subunit carrying each label from the
subunits carrying ligand. Check each endpoint against every occupied
site in the intervention. A direct edge observed in a partial assembly
persists on adding symmetry copies at fixed coordinates. A missing
edge in that subset leaves the full assembly unresolved.

The [SthK study](sthk.md) illustrates both the structural check and
a second question about the experiment. Were the measured widths
estimated independently or shared across fits? Keep reused parameters
linked to their original estimate when counting evidence.

## Check the attainable gain

The [held-out probe test](mbp_probe.md) used a different pair in MBP
and two acceptor chemistries. Before inspecting the measurements, the
[forecast script](../examples/forecast_mbp_probe.py) calculated the
largest simultaneous gain against the baselines. With absolute error
on a common scale, take the distance from the forecast to its closest
baseline. This bound follows from the triangle inequality and is
attained when the observation equals the forecast. For log ratios,
exponentiate this distance to get a factor. Perform the check separately
for each required condition. A favourable bound leaves the outcome open.
A bound below the required minimum rules out that gain for the condition.

Where several settings must explain one observation, intersect the
allowed intervals for that observation. Separate feasibility at each
setting can still leave the joint interval empty. The
[HiSiaP and SBD2 check](remote_reporters.md#could-any-observation-pass)
also bounds the gain against a reinforced receptor over all common
backbone fractions under independent additive probe noise.

When exploring other positions, intersect the bounds on the same
pair across settings before maximizing over pairs. A different
winner at each cutoff can overstate what any one measurement could
achieve. In the [remote pair scan](remote_pairs.md), the unoccupied
variance cancels from the comparison of bound models. Verify the
reference coverage separately even when its variance cancels.

Preserve a failed feasibility check and the planned comparison. Keep
the error and gain limits fixed once a prediction is committed. Report
agreement across the observation range, and withhold a remote conclusion
if a reporter is missing or directly contacted. Both new MBP measurements
are now development data. An independent protein test still needs matching
constructs and assay conditions, an explicit model of the reporter and
an unseen result.

## Check what a distance can reveal

To compare vector displacements, remove the same rigid motions from
every response. A mobile partner changes the reference frame if
translations and rotations are removed on the whole complex. Express
the result on the common receptor before taking a difference.

The [ligand response study](ligand_response.md) applies equal and
opposite unit forces along each reporter. Projecting the displacement
onto the force recovers the distance variance in model units. Report the
size of the displacement difference relative to the receptor alone
alongside the fraction of its squared norm visible in that direction.
Even a tiny difference can lie entirely outside a chosen direction.

## Check what the control holds fixed

An internal spring acts on two receptor positions. A cross spring
acts on one receptor position and one ligand atom. Even equal total
spring weights can add different stiffness to the receptor.
The [trace comparison](trace_control.md) applies both reinforcement
budgets to the same contacts. A closer response over all loads
can coincide with a larger difference at a specific reporter.
Compare controls on each identical load before taking medians.

## Separate the reporter from the intervention

When a measured distance involves mobile labels, compare the mean
and width separately. Keep the allowed orientations common across
states first, then let each structure exclude its own set. Remove the
partner at fixed receptor coordinates to check direct steric exclusion.
In the [MBP example](mbp_labels.md) the mean separation increases in
all ten settings, while only one setting predicts broadening.

For two independent sources of variance with fixed scale factors, the
squared width ratio is a weighted mean of the two squared ratios. The
weights are the fractions of variance in the reference state. This gives
a quick check on the entire range of mixtures. Correlation between the
two sources would require a separate covariance term in each state.

When absolute probe widths are available, a [triangle test](mbp_covariance.md#can-the-same-correlation-explain-both-states)
checks a single correlation without selecting an absolute backbone
scale. If it fails, bound the required magnitudes with different
correlations. Report at least one solution when possible. A compatible
solution alone cannot identify the actual covariance or its cause.
