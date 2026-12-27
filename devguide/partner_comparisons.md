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

A useful next case would supply an independent pair of distance
distributions for the same construct, labels and background with and
without the partner. Before reading the held-out effect, specify a
mapping to the reporter, an error limit and a minimum gain over both
simpler models. Record whether the observations support that gain
across their uncertainty range. Keep an unresolved comparison visible
when an endpoint is missing or directly contacted.
