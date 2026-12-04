# Functional sensitivity to an allosteric modulator

`assess_mutation_sensitivity` compares the response to a specific allosteric
intervention in a reference construct and an assayed variant. It reports the
directional loss and tests whether the unmodulated probe function supports
that interpretation.
[P04 objective](PROPOSED_EXTENSIONS.md#p04--epistasis-rescue-and-resistance-aware-mutation-design) ·
[AlloMT #15](https://git.uibcdf.org/MolI/allomt/issues/15)

## Provide matched observations

Build two `VariantInterventionResponse` records with the same reference
construct, assay endpoint and scale, probe definition, modulator and exposure,
conditions and site. Identify the observed substitutions in the reference
numbering. Each record has a probe-only and a probe-with-modulator observation.
Use either a measured response at a fixed probe level or a supplied response
summary from a probe titration, such as pEC50. Keep the same fit definition and
concentration reference for both pEC50 summaries.

Optionally attach a `ProbeCapacityCheck` with a minimum and a second
unmodulated observation. Define its own endpoint and unit while retaining the
variant and challenge context. For example, an untreated maximum on a scale
relative to the reference can supplement the primary potency comparison.

```python
from allomt import assess_mutation_sensitivity

report = assess_mutation_sensitivity(
    reference,
    variant,
    expected_direction="increase",
    minimum_reference_effect=0.2,
    minimum_loss=0.18,
    probe_tolerance=0.125,
    probe_capacity=capacity_check,
)
```

The within-construct effect is the probe-with-modulator value minus the
probe-only value. A positive `response_loss` means a smaller effect in the
expected direction. For an increase it is the reference effect minus the
variant effect. For a decrease the subtraction is reversed. The calculation
uses each of the four observations once in the resulting bounds.

The reference effect and loss must strictly exceed their declared minimums.
The probe-only variant-minus-reference difference must lie inside the inclusive
tolerance. A secondary capacity, when supplied, must meet its inclusive floor.
An out-of-range interval fails the corresponding criterion. Missing observations,
missing bounds and ranges that span a decision boundary leave that criterion
unresolved. A definite failure determines the overall outcome with all
criterion results retained. The operation evaluates the specified functional
endpoint and exposure. Binding affinity, molecular mechanism and in vivo
resistance require their own evidence.

## Replay published human CaSR responses

```bash
python examples/replay_casr_mutation_sensitivity.py --output /tmp/casr-sensitivity.json
```

The replay uses the human HA-CaSR Gq/IP-One assay. It compares shifts in
the pEC50 of extracellular calcium at 1 µM NPS R-568 and 5 µM NPS 2143.
The capacity check uses the calcium-only maximum as a percentage of the
untreated WT maximum. The table normalizes modulator-treated maxima within
each construct, so the secondary control uses the untreated column.
Mean ± SEM supplies descriptive envelopes. The thresholds are illustrative
and the ten comparisons share their reference and probe-only observations.
[Primary study, Table 3](https://doi.org/10.1038/srep46355) ·
[Pinned observations](validation/casr_mutation_sensitivity_protocol.json)

E837A meets the criteria at both exposures. Its oriented loss is 0.46
pEC50 units for NPS R-568 and 0.40 for NPS 2143. F684A loses part of the
negative modulator response and fails the untreated potency criterion.
I841A has a smaller response to the positive modulator and its untreated
maximum straddles the 70% floor. Withholding the E837A modulated potency
leaves the loss unresolved and preserves both probe-only decisions.
[Execution receipt](validation/casr_mutation_sensitivity_execution.json)
