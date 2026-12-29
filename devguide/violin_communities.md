# Communities of motion in the violin model

Do the same residues move together after a perturbation? First ask
how much of a proposed community map can be explained by the physical
contacts alone. [AlloMT #66](https://git.uibcdf.org/MolI/allomt/issues/66)
compares the two graphs on the same atoms. The [violin review](research/violin_model.md)
discusses the kinase experiments behind this question.

## Try a split residue

Here atoms 1 and 2 represent two parts of residue group 12. They share
a contact but have stronger correlations to their respective neighbors.
Use a caller-supplied [NetworkX](https://networkx.org/) installation.

```python
import networkx as nx
from allomt import CommunicationModel, ReceptorContext, compare_violin_communities

reference = ReceptorContext("four nodes", "A", (11, 12, 12, 13))
model = CommunicationModel(
    receptor=reference,
    node_atoms=(0, 1, 2, 3),
    contacts=((0, 1), (1, 2), (2, 3)),
    correlations=(
        (1.0, 0.8, 0.0, 0.0),
        (0.8, 1.0, -0.2, 0.0),
        (0.0, -0.2, 1.0, 0.8),
        (0.0, 0.0, 0.8, 1.0),
    ),
    provenance="constructed chain with a weak middle edge",
)
result = compare_violin_communities(
    {"chain": model},
    reference=reference,
    graph_backend=nx,
    backbone_sidechains=[(1, 2)],
)
(row,) = result.configurations
assert row.weighted.selected.communities == ((0, 1), (2, 3))
assert row.weighted.bridging_groups == (12,)
assert row.weighted.links[0].betweenness == 4
assert row.contact_only.selected.communities == row.weighted.selected.communities
assert row.against_contacts.gained_bridges == ()
```

Four unordered pairs use the middle edge on their shortest paths.
The contact control already resolves the split. The stronger correlations
within each community are insufficient to attribute the split to dynamics.

## Build comparable models

- Supply one or more named `CommunicationModel` objects. Use original
  atom indices in `node_atoms` and `contacts`. Index the square correlation
  matrix in node order. Specify the source, selection, sampling, contact
  criterion and estimator in `provenance`. A trajectory analysis needs a
  justified persistence rule. AlloMT consumes the resulting contact pairs.
- Supply `reference_atoms` in model node order for a different receptor.
  Each comparison requires the same reference nodes and a one-to-one
  mapping of their residue groups. Check the correspondence independently.
  The returned `atom_map` pairs each reference atom with a model atom.
- For a group with two nodes, explicitly declare its backbone and side-chain
  atoms in that order on the reference. The [violin model](https://pmc.ncbi.nlm.nih.gov/articles/PMC9957607/)
  uses Cα and Cβ. AlloMT trusts the declared roles. Keep single representatives
  for groups without a second suitable node. Only a declared pair in the
  same initial connected component can yield a `bridging_groups` entry.
  A split qualifies when the selected communities differ. A disconnected
  pair goes to `unresolved_groups`. A single node cannot answer this question.
- The [PKA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4217441/)
  used Cartesian mutual information. This implementation follows the
  correlation branch. Unbounded information scores and [CARDS](cards.md)
  sums have different scales and cannot be inserted as correlations.

## How the maps are computed

1. Construct an undirected graph with every node, including isolates.
   Collapse repeated contacts. Validate symmetric signed contact correlations
   within `1e-12`. Preserve the signed value and unrounded cost. Zero, two
   missing values (`NaN`) or magnitude below `min_abs_correlation` remove a
   contact from the weighted analysis. The control uses all supplied contacts
   with unit strength and length.
2. Use [negative log absolute correlation](https://doi.org/10.1073/pnas.0810961106)
   as path cost. To avoid zero-length cycles and floating point path comparisons,
   the [shortest-path calculation](https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.centrality.edge_betweenness_centrality.html)
   uses `max(1, round(1e9 * cost))`. This local convention can merge very
   close distances. A change of sign alone leaves the partition unchanged.
3. Start with the connected components and follow [Girvan–Newman](https://doi.org/10.1073/pnas.122653799).
   Recompute unnormalized edge betweenness after every removal. An unordered
   pair contributes one unit split among its shortest paths. For tied maxima
   within relative tolerance `1e-12`, take the first or last sorted reference
   edge. `removals` records the selected edge, score and tie count. A level
   is added when a connected component splits.
4. Evaluate [weighted modularity](https://doi.org/10.1103/PhysRevE.70.056131)
   on the **original** graph at every level. For each community subtract
   the square of its share of total degree from its share of internal edge
   weight, then sum. Strengths are absolute correlations scaled by their
   maximum for numerical stability. Choose the coarsest level within
   `1e-12` of the highest Q encountered on this hierarchy. Other removal
   orders can find larger Q. An edgeless graph has singleton communities
   and undefined Q (`None`).
5. For each pair of selected communities, `links` lists physical crossing
   contacts in the analyzed graph. Sum their betweenness **before any
   removals**. The community indices address `selected.communities` locally.
   `boundary_atoms` lists the endpoints of these contacts. Such a node can
   belong to a residue whose two representatives remain together.

Use `result.changes("before", "after")` for weighted changes and
`contact_only=True` for the control. `row.against_contacts` compares that
row's control to its weighted map. Compare unordered atom pairs, so
renumbering communities has no effect. Among pairs connected in both
original graphs, `joined` and `separated` report changes in shared
membership. `gained_support` and `lost_support` report changes in
reachability. Pairs disconnected in both graphs stay outside those
counts. Bridge gains and losses require resolved pairs in both maps.

## Controls at fixed contacts

Run the [example](../examples/compare_violin_communities.py) from the checkout.
Add `--bibtex` to export the [recorded methods](scientific_credit.md#dynamic-communities).

```bash
PYTHONPATH=src python -B examples/compare_violin_communities.py --tie-break both
```

All 15 physical contacts stay fixed. Moving node 1 out of the first
three-node community and node 3 into it joins four pairs and separates
four. Both maps have Q = 0.46774. Group 13 loses its split between nodes
2 and 3. All six atoms still touch crossing contacts. The contact-only
graph retains a single community in both cases. Both tie orders recover
the prescribed changes.

The third matrix has uniform cross-group correlations. All 15 edges
tie on the first removal. Either order gives Q = 0.08772 and four
communities. The surviving triple is (3, 4, 5) with the first order and
(0, 1, 2) with the last. Equal counts and Q can hide distinct maps.

## Saved villin frame

The optional CPU replay uses the MolSysMT fixture at revision
`942c8483cfcd63ad5dc864c6caf76323359f27c1`. Its SHA-256 is
`701372a9749186302717c0c85027e6177bebdeb43a09620f43b930f692898959`.
The example checks the digest before reading the file.

```bash
export ALLOMT_VILLIN_H5=../molsysmt/molsysmt/data/h5/traj_chicken_villin_HP35_solvated.h5
PYTHONPATH=src python -B examples/compare_violin_communities.py --villin "$ALLOMT_VILLIN_H5" --tie-break both
```

Select frame 0 and its 36 Cα nodes. MolSysMT supplies nonperiodic contacts.
ElastNetMT supplies [Gaussian network](https://doi.org/10.1016/S1359-0278(97)00024-2)
cross-correlations using its vectorized engine and all positive modes.
Use the same cutoff for contacts and springs within each model.
The [tests](../tests/test_violin.py) check the results with NetworkX 3.7
and ElastNetMT source revision `ef376ef07f1d6bdc6edf22191d323d86a8744622`.

| Cutoff | Contacts | Weighted communities | Weighted Q, first / last | Control communities | Control Q |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7 Å | 122 | 5 | 0.54257 / 0.54559 | 4 | 0.52973 |
| 8 Å | 143 | 5 | 0.49663 / 0.47706 | 4 | 0.45398 |

Of 630 comparable pairs, changing the cutoff joins 25 and separates 21
with the first order. The last order joins 51 and separates 38. The
two orders agree on 15 joins and 11 separations. Two pairs change in
opposite directions. Both contact controls agree on 36 joins and 15
separations. These are two deterministic sensitivity checks. They
cannot quantify uncertainty over all tied orderings. The
[consensus analysis](violin_consensus.md#one-villin-geometry) compares
the 26 unanimous changes against the unit-contact control and identifies
the sets of atoms that stay together throughout the four maps.

Changing the cutoff changes both topology and the modeled correlations.
The two models share one structure and provide no evidence for a change
of biochemical state or for a bridging residue. No dynamics were run.
Repeated all-pairs shortest paths make full hierarchies costly on large
graphs. Start with small networks. For a molecular comparison, specify
the representation and cutoffs in advance, compare independent replicas
within each condition and test the proposed contrast against a separate
functional readout.
