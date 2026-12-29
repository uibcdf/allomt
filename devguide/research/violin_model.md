# The violin model of dynamic allostery

**Literature note for [AlloMT #65](https://git.uibcdf.org/MolI/allomt/issues/65),
27 December 2026.** The instrument in [Ahuja, Taylor and Kornev (2019)](https://doi.org/10.1002/iub.2057)
and [Madan, Welsh, Kornev and Taylor (2023)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9957607/)
is the violin. The latter review gives the computational workflow and
illustrates the analogy in Figure 3.

## What changes when a protein is tuned?

The authors point both to the two lobes of the kinase and to the
physics of the instrument. A violin plate has resonance patterns with
regions that vibrate together and others that move in opposition.
Chladni patterns reveal the nodal lines of these vibrations. Changing
local elasticity changes the pattern. In a protein, binding or a
substitution could redistribute collective fluctuations and alter
function even when the average
structure changes little. A structural change remains possible.
[Cooper and Dryden (1984)](https://doi.org/10.1007/BF00276625) provided
the thermodynamic motivation for this possibility.

The word *violin* names a physical picture. Elastic network modes give
one approximation. The [2023 review](https://doi.org/10.1063/5.0138175)
also describes a trajectory-based analysis of communities.

1. Estimate dependence between motions in matched ensembles. The
   [original PKA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4217441/)
   used Cartesian mutual information with backbone and side-chain
   representatives. The review also discusses displacement correlations
   and torsional information. Mutual information alone carries no sign.
2. Build a graph constrained by persistent physical contacts. Convert
   stronger associations to shorter graph distances. Contact occupancy,
   dependence, edge length and community strength have distinct meanings.
3. Use [Girvan and Newman's algorithm](https://doi.org/10.1073/pnas.122653799)
   to split the graph. Recompute edge betweenness after removing the
   highest-betweenness edge. Inspect the partition hierarchy and modularity.
4. Compare community membership and connections across conditions.
   Ask which changes persist across independent trajectories and whether
   an independent functional readout distinguishes the hypotheses.

## Evidence from protein kinase A

[McClendon and colleagues (2014)](https://doi.org/10.1073/pnas.1418402111)
found ligand-sensitive communities that could divide familiar kinase
motifs. [Ahuja and colleagues (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5307475/)
compared wild-type PKA and Y204A. The ternary crystal structures were
very similar. The authors reported eight versus ten communities in the
matched simulation comparison and about 70-fold lower catalytic efficiency
for phosphate transfer to Kemptide in Y204A. ATP hydrolysis was much less
affected. The two assays discriminate functions that a single global
activity label would obscure. Community counts depend on the analysis
choices and do not by themselves identify the mechanism.

## What AlloMT can compare

- [Communication routes](../../src/allomt/communication.py) consume
  contacts and correlations for paths between selected endpoints. The
  path search includes artificial endpoints. A community analysis needs
  the original undirected network with its physical nodes.
- [CARDS](../cards.md) measures dependence between rotamers and dynamical
  regimes. Its sums can exceed one. Substituting a sum directly for a
  bounded similarity in a negative logarithm can give invalid distances.
- [Sequence covariation](../site_coevolution.md) compares aligned positions
  across homologs. Its signed residuals describe a different population
  and do not provide dynamical edges.

## Implementation follow-up on 28 December 2026

[#66](../violin_communities.md) implements the correlation-based
community comparison with a contact-only control, explicit backbone
and side-chain pairs and [runtime credit](../scientific_credit.md#dynamic-communities).
The synthetic controls and single-frame elastic networks show why tie
handling and the contact definition matter. [#67](../violin_consensus.md)
measures how often pairs share a community and how sensitive they are
to these choices. Its replicate controls are synthetic.
[#71](../pdz2_motion.md#community-changes) uses signed displacement
correlations from 40 PDZ2 runs to weight shared Cα contacts. Each map
summarizes ten runs. The seven unanimous pair changes seen in both
starting families all reverse direction.
[#72](../pdz2_holdout.md#community-changes) withholds five runs per
system. None of the seven changes recurs unanimously across the two
subsets. One other change repeats on locally selected weighted graphs
from NMR starts. Functional interpretation remains open.
