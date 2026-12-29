# Allosteric changes in assembly distributions

`compare_assembly_distributions` compares reported assembly fractions under
two interventions. `compare_assembly_responses` quantifies how a preceding
exposure changes the response to the same added intervention.
[Assembly objective N12](RESEARCHER_NEEDS.md#n12--modulate-molecular-association-through-allosteric-regions) ·
[P09](PROPOSED_EXTENSIONS.md#p09--additional-intervention-types-and-association-mechanisms) ·
[AlloMT #16](https://git.uibcdf.org/MolI/allomt/issues/16)

## Specify the assembly and the measurement

Give each state an `AssemblyState` with a stable ID and the integer counts of
its molecular components in one particle. The context records the target,
shared conditions and denominator. Match those fields and the state
identities across samples. Output shifts follow the reference context order.

Choose a basis explicitly.

| Basis | Interpretation of one reported fraction |
| --- | --- |
| `particle_fraction` | Fraction of particles in the declared assembly. |
| `subunit_fraction` | Fraction of the declared subunit pool in the assembly. Identify that pool in the normalization. |
| `signal_fraction` | Relative assay signal assigned to the assembly using the declared denominator. |

Use `AssemblyFraction` to attach a dimensionless estimate in [0, 1] and
optional enclosing bounds. `AssemblyDistribution` retains the source and
ordered exposures, with agent, level and relevant timing in the labels.
Use a tuple, list or ordered iterator. Repeated labels remain distinct
steps. Sets and mappings cannot supply an exposure history in distribution,
function, selection or measurement records.
[Order control](decision_boundaries.md#assembly-history)
Include a measured zero explicitly. Omitting a fraction leaves the state
unobserved. `unreported_fraction` records the point remainder of the original
denominator. The comparison preserves the reported fractions without
renormalization.

## Compare two or four conditions

```python
from allomt import compare_assembly_distributions, compare_assembly_responses

pair = compare_assembly_distributions(no_added_ligand, with_phe, neutral_margin=0.05)
response = compare_assembly_responses(
    no_added_ligand,
    with_phe,
    with_fbp,
    fbp_then_phe,
    neutral_margin=0.05,
    response_margin=0.05,
)
```

The paired change is treated minus reference. Total variation is half the
sum of absolute shifts when both distributions are complete. Its optional
bounds enclose the sum of componentwise absolute differences and stay in
[0, 1]. Missing estimates or unreported fractions withhold total variation
while retaining individual comparisons.

For the four-condition comparison the same final exposure must be appended
to both reference histories. The result subtracts the response without
background from the response with background, consuming each observation
once per assembly. Both operations reserve directional calls for bounds
that lie entirely outside the declared neutral margin. Bounds entirely inside
the margin give `within_margin`. Bounds require the joint coverage appropriate
to the intended interpretation. Complete assembly redistribution describes
an endpoint contrast on the declared basis. Direct interface engagement,
association rates and effects on function require their own observations.

## Replay PKM2 under two allosteric ligands

```bash
python examples/replay_pkm2_assembly_distributions.py --output /tmp/pkm2-assembly.json
```

The replay uses the five bars in Figure 4B. Heights are read from the pinned
published image. The ±2 percentage-point ranges describe figure-reading
precision. The starting preparation is the study's apo* with no added ligand
and reported residual FBP. Percentages are shares of assigned native-MS
signal. [Primary figure](https://doi.org/10.7554/eLife.45068.015) ·
[Pinned bar coordinates](validation/pkm2_assembly_distributions_protocol.json)

Added FBP raises the tetramer signal share from about 59% to the top of the
plot, a change of **+41 percentage points**. Phe without added FBP lowers it
by about **28 points**. Phe added after FBP stays within the five-point margin
for the plotted tetramer signal, giving a conditional response difference
of approximately **+28 points**. Both plotted addition orders reach the top
of the chart within the reading precision. A control with the apo* dimer
observation withheld retains the tetramer shift and withholds total variation.
[Execution receipt](validation/pkm2_assembly_distributions_execution.json)
