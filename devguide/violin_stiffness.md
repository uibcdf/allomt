# Perturbing the stiffness of one residue

Does a local change in the spring network alter which residues share a
community away from the changed contacts? [AlloMT #68](https://git.uibcdf.org/MolI/allomt/issues/68)
uses a finite change of the weights of existing springs and compares
[violin communities](violin_communities.md) at fixed contact topology.

[Rodgers and colleagues (2013)](https://doi.org/10.1371/journal.pbio.1001651)
varied springs incident on individual residues in a study of cooperativity
in CAP. Here the intervention is applied to a Gaussian network model
(GNM) from ElastNetMT. The response is measured by community membership
and signed correlations. Estimating a binding free energy or mapping a
specific chemical substitution to a spring factor lies outside this scan.
The [conformer test cases](conformer_stiffness.md) repeat the villin
experiment and show how to follow fixed reporters across PDZ2 models.

## Reproduce the example

Use the [pinned MolSysMT villin input and provider versions](violin_communities.md#saved-villin-frame)
with NetworkX. The [example](../examples/scan_violin_stiffness.py) runs on
CPU. Use `--bibtex` for [credit](scientific_credit.md#local-stiffness).
The main scan uses factors 0.5 and 2. A separate sensitivity check
uses four additional factors.

```bash
export ALLOMT_VILLIN_H5=../molsysmt/molsysmt/data/h5/traj_chicken_villin_HP35_solvated.h5
PYTHONPATH=src python -B examples/scan_violin_stiffness.py --villin "$ALLOMT_VILLIN_H5"
PYTHONPATH=src python -B examples/scan_violin_stiffness.py --villin "$ALLOMT_VILLIN_H5" --sensitivity
```

For a small analytical check, set `PYTHONPATH=src:examples` and reuse
the same input. Select the first three Cα atoms, a path at 4.5 Å.

```python
from math import isclose, sqrt
import os
from pathlib import Path

import allomt
import networkx as nx
from scan_violin_stiffness import network, villin_system

system, reference = villin_system(Path(os.environ["ALLOMT_VILLIN_H5"]))
chain = network(system, (8, 25, 44), "4.5 angstrom")
scan = allomt.scan_violin_stiffness(
    [chain], reference=reference, groups=(1, 2), factors=(4,), graph_backend=nx
)
endpoint, middle = scan.effects
assert (endpoint.atom, middle.atom) == (8, 25)
assert len(endpoint.changes.unchanged) == 3
unit, doubled, left, center = scan.evaluations
assert left.modified_contacts == ((8, 25),)
assert isclose(left.max_abs_correlation_change, 2 / sqrt(10))
assert center.max_abs_correlation_change < 1e-12
```

The three-node path intentionally triggers ElastNetMT's low-degree
warning. Let the independent spring extensions be u and v. After
centering, the three coordinates are proportional to (−2u−v, u−v, u+2v).
With equal variances, the correlation of the first two nodes is −1/√10.
Quadrupling the first spring divides the variance of u by four and gives
+1/√10. All three nodes still share a community. Scaling both springs
at the middle node preserves all normalized correlations.

## Design a scan

For each sample and setting, supply a `ViolinNetwork` with a replicate
identifier, setting name, callable `build` and explicit provenance.
The [example factory](../examples/scan_violin_stiffness.py) binds the
system, atom selection, cutoff, boundary and engine with
`functools.partial`. AlloMT calls `build(spring=...)` with a positive
constant or a callback accepting contact lengths and source atom pairs.
ElastNetMT owns contact construction, weighted force constants and the
all-mode correlations. The callback uses atom identities only.

- Supply one node per modeled residue on a common reference atom axis.
  Use molecule-wide **group indices** for targets. Author residue
  numbers and GNM matrix positions have different meanings. The scan
  checks the provider's atom and group map. A single node per group
  cannot assess a backbone to side-chain split.
- Use a connected, scalar, unit-spring GNM. Each intervention multiplies
  every existing spring touching one target by the same positive,
  dimensionless factor. Test each group and factor separately. Omit the
  unit factor, which is already the reference. Zero would delete edges.
  More highly connected targets receive more modified springs at equal
  factor. Compare the recorded neighborhoods before comparing targets.
- Supply every replicate and setting combination once. Fix coordinates,
  selection, boundary, cutoff and numerical settings within a factory.
  Record the frame, model version and settings in provenance. The caller
  owns the geometry and sample independence. For each intervention AlloMT
  verifies the ordered nodes, symmetric contacts, off-diagonal force
  constants and zero row sums. The factory may vary the cutoff across
  settings. Within one setting the intervention must preserve the contacts.
- AlloMT rebuilds weighted maps with both edge tie orders. Identical
  topologies share a unit-contact control within each comparison. A
  separate doubling of **every** spring should halve the covariance
  and preserve normalized correlations. A maximum absolute correlation
  drift above 1e-10 or a change in reachability or the selected partition
  in this control stops the calculation.
- Each setting and replicate requires two controls plus one solve per
  target and factor, followed by two graph analyses per correlation
  matrix. Full Girvan–Newman hierarchies and pairwise records are
  expensive. Start with a few prespecified groups and small graphs.

## Interpret the result

`scan.evaluations` records each network's modified contacts, provider
attribution and maximum absolute change over all off-diagonal signed
correlations. `scan.consensus` retains the original comparisons and
their [paired categories](violin_consensus.md#read-a-contrast).
For each target and factor, `effect.changes` compares the intervention
to the unit reference across all replicate, setting and edge-order cells.
A join or separation requires the same direction in every cell.
Always inspect the intermittent, opposed and incomplete counts.

`effect.outside_atoms` excludes **both endpoints** of every modified
spring, taking the union over the entire panel. `effect.outside` retains
the categories for pairs drawn from these remaining atoms. This
definition describes graph adjacency to the intervention. It imposes
no additional spatial or sequence-distance criterion. An empty outside
set can mean that every atom is incident to a modified spring.

`effect.correlations` contains the signed values before and after each
unanimous membership change, including noncontact pairs. Each entry keeps
the contact flag, setting and replicate. A second tie order reuses the
same correlations. Inspect shared endpoints. A single node changing
communities can give many pair changes.

## Villin observations

Use the sixth node of each successive 12-node segment in frame 0.
These three positions were chosen by sequence spacing before inspecting
the response. At 7 and 8 Å the unit networks contain 122 and 143
contacts respectively. In both models doubling every spring changes
the correlations by less than 3 × 10⁻¹⁶. All 630 pairs preserve their
membership in this control. The contact-only partitions stay fixed
within each setting and tie order.

| Target (group, atom) | Springs at 7 / 8 Å | Factor | Joined | Separated | Outside joined / separated | Intermittent | Opposed |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |
| Asp46 (6, 82) | 8 / 9 | 0.5 | 0 | 0 | 0 / 0 | 100 | 19 |
| Asp46 | 8 / 9 | 2 | 0 | 0 | 0 / 0 | 126 | 2 |
| Phe58 (18, 265) | 8 / 10 | 0.5 | 0 | 0 | 0 / 0 | 163 | 12 |
| Phe58 | 8 / 10 | 2 | 2 | 3 | 1 / 0 | 186 | 36 |
| Lys70 (30, 474) | 9 / 10 | 0.5 | 9 | 0 | 9 / 0 | 138 | 2 |
| Lys70 | 9 / 10 | 2 | 0 | 0 | 0 / 0 | 123 | 15 |

All 630 pairs are reachable for each primary comparison. The outside
sets contain 325 pairs for Asp46 and 300 each for Phe58 and Lys70.
All nine unanimous joins on softening Lys70 involve Leu42, atom 25.
These observations share an endpoint. Counting nine independent
signals would overstate the evidence.

**The same community change can accompany opposite correlation changes.**
Leu42 and Ser43 (atoms 25 and 44) join under both interventions below.
Their direct correlation remains positive. The change in that correlation
has opposite signs.

| Intervention | ΔC at 7 Å | ΔC at 8 Å |
| --- | ---: | ---: |
| Phe58 × 2 | −0.010805 | −0.015193 |
| Lys70 × 0.5 | +0.006151 | +0.008450 |

The hierarchy depends on the full graph. Sharing a community alone is
insufficient to infer that the pair's own correlation increased.

### Exploratory sensitivity check

After inspecting the primary results we repeated the three targets with
factors 0.8, 1.25, 0.999999 and 1.000001. At Phe58, a factor of 1.25
produced 12 unanimous joins, nine outside. The other moderate cases
produced no unanimous changes. Neither near-unit perturbation changed
any selected partition. The outside counts vary with perturbation
magnitude. A larger factor need not yield more unanimous changes.

These are technical comparisons on one geometry. An interpretation of
biological allostery needs independent samples, a justified intervention
and functional evidence. The [regression tests](../tests/test_violin_stiffness.py)
cover assay failures, the analytical path and the optional primary replay.
