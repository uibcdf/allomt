# Sequence covariation between a candidate site and a functional region

Does a candidate residue vary with a functional residue more than their
other associations in the family would suggest? Use
`assess_site_coevolution` on a curated multiple sequence alignment.
It returns each requested pair, including unscorable pairs. The
[violin model](research/violin_model.md) asks a separate question about
coordinated motions within a protein.

## Try a four-column control

```python
from allomt import ProteinAlignment, ResidueIdentity, assess_site_coevolution

residues = tuple(ResidueIdentity("A", str(i), "A") for i in (5, 7, 20, 24))
alignment = ProteinAlignment(
    reference_id="ref",
    sequence_ids=("ref", "b", "c", "d"),
    sequences=("AAAA", "AACC", "CCAA", "CCCC"),
    residues=residues,
    provenance="two independent binary factors, each copied once",
)
result = assess_site_coevolution(
    alignment, site=[residues[0]], functional=[residues[1], residues[2]]
)
matched, unrelated = result.pairs
assert result.effective_sequences == 4
assert matched.information_bits == 1
assert abs(matched.corrected_bits - 2 / 3) < 1e-12
assert unrelated.information_bits == 0
assert abs(unrelated.corrected_bits + 1 / 3) < 1e-12
```

From the checkout, run the [examples](../examples/compare_site_coevolution.py)
with Python alone or export the [method references](scientific_credit.md#sequence-covariation)
with Ackredit.

```bash
PYTHONPATH=src python -B -S examples/compare_site_coevolution.py
PYTHONPATH=src python -B examples/compare_site_coevolution.py --bibtex
```

## Input and mapping

Supply at least two aligned protein sequences with distinct identifiers.
Use uppercase one-letter codes for the 20 canonical amino acids and
`-` for a gap. The reference is a counted row. Give every original
column its reference `ResidueIdentity` or `None`. Here `residue_name`
uses the same one-letter code as the reference. Keep the chain and
residue identifier, including insertion codes, in the declared numbering
scheme. A reference gap needs `None`. Verify the correspondence before
using the same selections for an experimental or structural comparison.

Choose two nonempty, disjoint ordered residue lists. A missing position
remains in the output. A conflicting name at a mapped position is an
error. The output order follows the site list, then the functional list.
Column indices start at zero. Keep the family definition, source, alignment
version, exclusions and mapping procedure in `provenance`. AlloMT receives
these inputs and performs no sequence searches or alignment construction.

## Reading the result

1. Use every column with no gaps in any row, including conserved columns
   and columns with no mapped reference residue. Report `non_gap_rows`
   on the original axis. A common column set avoids treating shared gaps
   as substitutions. A single fragment may exclude many columns. Inspect
   that loss and evaluate alignment sensitivity before interpreting scores.
2. Count each row's neighbors with **strictly greater than 80% identity**
   on the complete columns, including itself. Give that row the reciprocal
   count, following the weighting criterion of [Morcos and colleagues,
   equation 2](https://doi.org/10.1073/pnas.1111471108). Set `reweight=False`
   for unit weights. `effective_sequences` is the sum of weights. It gives
   no assurance of independence. With no complete columns weights are
   unavailable.
3. Use the weighted empirical distribution with no pseudocounts. Report
   entropy and mutual information in bits. For each complete column
   compute its mean information with all other complete columns. The
   global mean counts every unordered pair once and excludes the diagonal.
4. For a variable pair, compute the average product correction (APC)
   following [Dunn, Wahl and Gloor, equation 5](https://doi.org/10.1093/bioinformatics/btm604).
   Multiply the two column means and divide by the global mean.
   `corrected_bits` is the raw information minus this background (MIp).
   Preserve its sign. Negative values indicate less association than this
   background predicts. They have no activating or inhibitory meaning.

AlloMT reports bits in place of the paper's base-20 units. Weighting and
the restriction to at least three complete columns for a background
comparison are explicit choices here. For N rows and L complete columns,
neighbor counts cost O(N²L) comparisons and the background costs O(NL²)
observations. The implementation targets small curated alignments. It
retains individual pair scores only for requested positions.

| Pair status | What is available |
| --- | --- |
| `unmapped` | At least one requested residue is missing from the column map. |
| `gapped` | Both positions map but one or both columns have gaps. |
| `conserved` | A constant column forces raw MI to zero. The corrected score is withheld. |
| `insufficient_columns` | Two variable columns have raw MI but no other column for comparison. |
| `zero_background` | Every off-diagonal MI is zero, so APC would divide by zero. |
| `scored` | Both raw and corrected scores are defined, including a possible zero residual. |

## What the controls show

The example uses synthetic factors X and Y. Positions 1 and 2 copy X.
Positions 3 and 4 copy Y. The two factors are independent and balanced
unless indicated. The table uses one-based positions for readability.

| Control | Sum of weights | Raw MI (1,4) | MIp (1,2) | MIp (3,4) |
| --- | ---: | ---: | ---: | ---: |
| Two pairs | 4 | 0 | 0.6667 | 0.6667 |
| One shared label at all positions | 2 | 1 | 0 | 0 |
| Two X and four Y columns | 4 | 0 | 0.9143 | 0.2286 |
| Eight extra copies of the first row, unit weights | 12 | 0.0925 | 0.3717 | 0.3717 |
| Same rows with identity weighting | 4 | 0 | 0.6667 | 0.6667 |

Two pairs can each share one bit and have different residuals because
their other associations differ. Duplicating one row creates a spurious
association between X and Y. Weighting restores the balanced result in
this constructed example.

Now interpret X as an inherited lineage label. The first pair still has
a pooled residual of 2/3 bit. Within either lineage the two columns are
constant. The same observations therefore admit a lineage explanation.
APC and sequence weighting cannot rule out shared ancestry, indirect
association or physical proximity. This calculation provides neither a
direct-coupling model nor statistical coupling analysis (SCA). It cannot
establish allostery. An evaluation on proteins needs independently
defined families, conservation and distance controls and a separate
functional measurement.

[Regression checks](../tests/test_site_coevolution.py) verify the
correction against entropy identities on expanded frequency tables,
including overlapping sequence neighborhoods and incomplete mappings.
