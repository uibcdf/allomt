# Stability of violin communities

Which atom pairs stay together across analyses? Which changes follow
a parameter, a tie rule or a replicate? [AlloMT #67](https://git.uibcdf.org/MolI/allomt/issues/67)
takes the selected partitions from [violin comparisons](violin_communities.md).
It measures agreement separately for the correlation graph and the
unit-contact control. All counts and fractions are dimensionless.
The [local stiffness scan](violin_stiffness.md) applies these comparisons
to the effect of reweighting the springs incident on one residue.

## Start with two tie orders

Run the following from the checkout with `PYTHONPATH=src:examples`.
The example uses NetworkX to construct the input maps. The consensus
calculation itself only needs AlloMT and the Python standard library.

```python
import allomt
from compare_violin_communities import controls

runs = [
    allomt.ViolinRun("sample A", "fixed contacts", controls(order))
    for order in ("first", "last")
]
panel = allomt.assess_violin_consensus(runs)
before = panel.map_for("before")
assert before.cores == ((0, 1, 2), (3, 4, 5))
assert panel.changes("before", "after").lost_bridges == (13,)
assert panel.against_contacts("before").gained_bridges == (13,)

tie = panel.map_for("tied")
pair = next(p for p in tie.pairs if p.atoms == (0, 1))
assert pair.together == (False, True)
assert pair.fraction == 0.5
assert pair.by_tie_break.fraction == 1
assert pair.by_replicate.fraction is None
```

The two orders disagree on the pair. Only one sample was analyzed,
so the example provides no between-replicate comparison.

## Arrange the runs

One `ViolinRun` contains a replicate identifier, a setting name and a
`ViolinComparison`. Supply at least two runs. Use exactly one analysis
for each combination of replicate, setting and edge tie order. A factor
can have a single level. Missing cells, duplicate keys and reuse of the
same comparison object in multiple cells are errors.

- **Replicate** identifies a sampling unit. Use the same identifier when
  reanalyzing one sample. Confirm independence from how the samples were
  obtained. Different strings cannot establish independence.
- **Setting** names a fixed combination of analysis parameters. Map each
  cutoff or threshold choice to a distinct setting. AlloMT checks that the
  correlation threshold stays constant within a setting. Describe other
  choices in the input provenance and verify them before combining results.
- **Tie order** comes from the comparison. To vary it, use identical
  receptor, atom mapping, signed contacts and provenance at fixed replicate
  and setting.
- **Conditions** are configuration labels within each comparison. Align
  the labels, reference receptor, node set and backbone and side-chain
  roles across runs. The original model can use a different atom order.
  Use matched samples for paired condition contrasts. For unrelated
  samples, summarize each condition in its own panel.

`panel.runs` retains the original analyses sorted by replicate, setting
and tie order. Each pair's `together` tuple follows that order. The results
preserve missing graph support even though the design is complete.

## Read the consensus

1. For each unordered reference atom pair, record `True` if the nodes
   share a selected community, `False` if separated and `None` if the
   original graph cannot connect them. The `pairs` tuple stores the
   upper triangle without the diagonal. No community labels are matched
   between maps.
2. Divide the number of `True` entries by `supported`, the number of
   reachable runs. The resulting `fraction` is undefined without support.
   For a declared backbone and side-chain pair, `representative_group`
   identifies the residue and `bridge_fraction` gives the fraction split
   among reachable runs. A single representative cannot test bridging.
   Every supported run has equal weight. Coverage differences can give
   replicates unequal influence. Inspect the vector before interpreting
   the fraction.
3. `cores` groups atoms with identical membership in **every** selected
   partition. These are intersections of communities across runs, including
   singleton blocks. A conditional fraction of one on partial coverage
   cannot place two nodes in the same core. No majority threshold or
   recursive clustering is applied.
4. Inspect `by_setting`, `by_tie_break` and `by_replicate`. Each compares
   unordered run pairs that differ in just the named factor. Within a
   fixed combination of the other factors, if a pair is together in T
   maps and apart in A, there are T × A disagreements among
   (T + A)(T + A − 1)/2 comparable run pairs. Sum the counts across
   combinations before dividing. `possible` includes unavailable run
   pairs. Zero comparable pairs gives `fraction=None`. A factor with one
   level has zero possible comparisons. These counts share observations
   and do not measure statistical significance.

The [pair consensus index](https://doi.org/10.1023/A:1023949509487)
and the [network consensus matrix](https://doi.org/10.1038/srep00336)
motivate the pair frequencies. AlloMT uses graph reachability for
eligibility and intersects selected partitions to define cores.
[Method credit](scientific_credit.md#community-consensus) describes the scope.

## Read a contrast

Use `panel.changes("before", "after")` within runs or
`panel.setting_changes("villin", "7 angstrom", "8 angstrom")` with
replicate and tie order fixed. Both accept `contact_only=True`.
`panel.against_contacts(label)` compares the unit-contact graph to the
weighted graph within runs.

| Pair class | Interpretation over the matched comparisons |
| --- | --- |
| `incomplete` | At least one endpoint map lacks reachability for the pair. This takes precedence. |
| `joined`, `separated` | Every comparison changes in the indicated direction. A declared representative pair loses or gains a bridge respectively. |
| `unchanged` | No comparison changes membership. The initial membership may differ across replicates. |
| `intermittent` | A change in one direction occurs in only some comparisons. |
| `opposed` | Both directions occur, possibly alongside unchanged observations. |

### Withhold complete replicates

Use `panel.replication("before", "after", discovery=["A"], validation=["B"])`
to ask which unanimous changes in A recur in B. A change in only one
setting or tie order cannot qualify. [Examples and scope](pdz2_holdout.md#check-replication-in-a-consensus-panel)
include an empty discovery set and an unsupported validation pair.
Choose the split before fitting contact rules or selecting pairs.

## Constructed controls

```bash
PYTHONPATH=src python -B examples/assess_violin_consensus.py
```

The [example](../examples/assess_violin_consensus.py) crosses two constructed
replicate labels, two parameter settings and two edge orders. The original
six-node redistribution joins four pairs and separates four in all eight
runs. Its unit-contact control stays unchanged. Separate controls make
eight pairs sensitive only to the setting, eight only to the replicate
and six only to the tie order. For two conditions with identical consensus
fractions, eight pairs change in opposite directions between replicates.
Subtracting the frequencies alone would miss every reversal.

## One villin geometry

Use the [pinned input and environment](violin_communities.md#saved-villin-frame)
from the original replay. Add `--bibtex` to export the recorded bibliography.

```bash
export ALLOMT_VILLIN_H5=../molsysmt/molsysmt/data/h5/traj_chicken_villin_HP35_solvated.h5
PYTHONPATH=src python -B examples/assess_violin_consensus.py --villin "$ALLOMT_VILLIN_H5"
```

At frame 0, cross two GNM cutoffs with two edge orders on 36 Cα nodes.
All 630 atom pairs have complete support. In the weighted maps 76 pairs
always share a community, 446 always stay apart and 108 vary. The six
multi-atom cores have sizes 9, 6, 6, 4, 3 and 2. Six atoms form singletons.
Of the 108 varying pairs, 81 respond to both factors, 26 only to the cutoff
and one only to the edge order. No between-replicate comparison is available.

| 7 to 8 Å | Joined | Separated | Unchanged | Intermittent | Opposed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Weighted | 15 | 11 | 523 | 79 | 2 |
| Unit contacts | 36 | 15 | 579 | 0 | 0 |

Of the 26 unanimous weighted changes, nine joins and five separations
also occur with contacts alone. The remaining six joins and six separations
occur where the contact control stays unchanged. The cutoff changes both
the contacts and the modeled dynamics. These twelve pairs describe a
difference between model predictions on one geometry. They cannot
establish an allosteric response or sampling reliability. The two tie
orders probe only two possible paths through the splitting procedure.

For a condition study, predefine settings and sample identities, compare
within-condition replicate disagreement to the proposed change, then
check the physical interpretation against independent functional evidence.
The [regression tests](../tests/test_violin_consensus.py) verify support,
direction, matched counts, recorded methods and the optional saved frame.
