# Functional rescue by a second substitution

`assess_mutation_rescue` evaluates whether adding a candidate substitution
recovers a declared allosteric response in an affected construct. Supply four
`FunctionalVariant` records for the reference, affected single, candidate
single and exact double. The assay must match in endpoint, probe, intervention
and exposure, preparation, unit and site. Residue identities refer to the
caller-declared reference numbering.
[P04](PROPOSED_EXTENSIONS.md#p04--epistasis-rescue-and-resistance-aware-mutation-design) ·
[AlloMT #14](https://git.uibcdf.org/MolI/allomt/issues/14)

## Declare the response and tolerance

By default the response is the four-arm modulation contrast. Use
`response="intervention_at_fixed_probe"` when the data establish only the change
from probe alone to probe plus modulator. Both are signed differences on the
assay's additive endpoint scale.

```python
from allomt import assess_mutation_rescue

result = assess_mutation_rescue(
    reference,
    affected,
    suppressor,
    double,
    desired_change="increase",
    reference_tolerance=0.15,
    minimum_improvement=0.05,
    probe_only_tolerance=0.15,
    response="intervention_at_fixed_probe",
)
```

The thresholds use the declared endpoint unit. First establish that the
affected single is outside the reference tolerance in the opposite direction
from the desired change. Then test whether the double improves on that single
by strictly more than the minimum. With both established, the reference
tolerance classifies the double as `restored`, `partial` or `overcorrected`.
The other outcomes are `no_deficit`, `no_improvement` and `unresolved`.
Without bounds, a point estimate leaves its corresponding criterion unresolved.

The optional probe-only criterion separately compares the double and reference
without the modulator. A design requiring both recovery and preservation can
require both `status == "restored"` and `probe_only_requirement == "met"`.
An unavailable modulated arm can leave the probe-only comparison evaluable.

The epistasis contrast is `double - affected - suppressor + reference` on the
chosen response scale. Each construct contributes once to the interval. The
direct improvement uses `double - affected`. It can be evaluable even when the
candidate single's response is unavailable. These phenotypic contrasts
depend on the endpoint, intervention and dose. Folding, expression, affinity
and microscopic mechanism require their own evidence.

[Method and data credit](scientific_credit.md#criteria-in-earlier-operations)
keeps the second-order contrast separate from the source of the reporter
measurements. The replay retains the record with each case.

## Replay published LacI observations

```bash
python examples/replay_laci_mutation_rescue.py --output /tmp/laci-rescue.json
```

The protocol pins the authors' summary and processed biological replicates
by revision and digest. It retains 48 reported means and SEMs for the O2
reporter context with 260 nominal repressors per cell, at 0, 25 and 1,000 µM
IPTG. The 18 comparisons share controls and genotype observations. Bounds
are descriptive envelopes of mean ± SEM, with complete interval propagation
and no confidence-level interpretation. The displayed margins are illustrative.
[Primary study](https://doi.org/10.1073/pnas.1907869116) ·
[Protocol](validation/laci_mutation_rescue_protocol.json)

At 25 µM the nine comparisons have no established directional deficit because
the affected-single bounds exclude the declared deficit. At 1,000 µM four
cycles fail the improvement requirement and five stay unresolved. The
Y20I–Q294V double at 1,000 µM has positive epistasis across the descriptive
envelope, while improvement over Y20I straddles the minimum and the
unmodulated reporter requirement fails. Two masked replays show how removing
the candidate single or double affects different parts of the decision.
[Execution receipt](validation/laci_mutation_rescue_execution.json)
