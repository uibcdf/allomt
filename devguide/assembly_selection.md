# Select candidates against assembly objectives

`select_assembly_candidates` evaluates supplied candidate exposures against
required assembly and optional functional changes. The result preserves the
source evidence and decision for every criterion.
[AlloMT #18](https://git.uibcdf.org/MolI/allomt/issues/18) ·
[P09 objective](PROPOSED_EXTENSIONS.md#p09--additional-intervention-types-and-association-mechanisms)

## Declare the objective and measured exposures

Use an `AssemblyDesignObjective` to specify the assembly context, reference
history and inclusive ranges. The context includes the sample conditions,
fraction basis, normalization and declared states. Each candidate carries
an ID and the exact ordered treated history. One candidate can appear at
several exposures.

| Measure | Value evaluated |
| --- | --- |
| `fraction` | Treated fraction of one declared assembly. |
| `shift` | Treated minus reference fraction of one declared assembly. |
| `total_variation` | Redistribution over the complete declared composition. |
| `observed_change` | Functional change observed under the matching histories and objective assay. |
| `residual` | Observed minus predicted function from a compatible fixed-activity mixture. |

Assembly measures use dimensionless fractions. Functional measures require
an `AssemblyFunctionalContext` and use its declared endpoint unit. A
residual requires a shared physical pool. Supply an
`AssemblyDistributionComparison` or enriched `AssemblyFunctionAssessment`
for each exposure.

```python
from allomt import (
    AssemblyDesignCandidate,
    AssemblyDesignCriterion,
    AssemblyDesignObjective,
    select_assembly_candidates,
)

objective = AssemblyDesignObjective(
    context,
    reference_exposures=(),
    criteria=(
        AssemblyDesignCriterion(
            "fraction", "dimensionless", minimum=0.7, assembly_id="tetramer"
        ),
        AssemblyDesignCriterion(
            "shift", "dimensionless", minimum=0.1, assembly_id="tetramer"
        ),
    ),
)
selection = select_assembly_candidates(
    objective,
    candidates=(AssemblyDesignCandidate("compound", tested_exposures, comparison),),
)
```

An interval entirely inside the required range passes. A disjoint interval
fails. A crossing, missing or incompatible interval leaves the criterion
unresolved. A definite failure takes precedence for the overall exposure.
Every requirement must pass for shortlist entry. An independent functional
requirement can use matched observations when an optional model has
incompatible inputs.
[Assembly comparisons](assembly_distributions.md) ·
[Assembly and function](assembly_function.md) ·
[Plan measurements for unresolved exposures](measurement_planning.md#plan-measurements-for-assembly-candidates)

## Replay published PKM2 gradient profiles

```bash
python examples/replay_pkm2_assembly_selection.py --output /tmp/pkm2-assembly-selection.json
```

For each profile in Figure 1c, divide the reported PKM2 immunoblot signal
summed over the tetramer-enriched window, fractions 27–36, by the signal
summed over all reported fractions, 16–36. Replicate means and extrema
supply the points and descriptive bounds. The lower-mass window pools
monomer and dimer, so it stays unassigned in the assembly comparison.
The protocol pins the source workbook, figure and derived replicate sums.
[Primary study, Figure 1c](https://doi.org/10.1038/s41467-024-51875-9) ·
[Pinned inputs](validation/pkm2_assembly_selection_protocol.json)

Require at least 70% of the measured signal in the tetramer-enriched
window and an increase of at least 10 percentage points versus vehicle.
FBP meets both illustrative criteria. NaHS fails the fraction requirement.
The combined exposure remains unresolved because its replicate ranges
cross the thresholds. Adding a functional criterion leaves the FBP
exposure unresolved because the input provides no matched activity contrast.
[Execution receipt](validation/pkm2_assembly_selection_execution.json)
