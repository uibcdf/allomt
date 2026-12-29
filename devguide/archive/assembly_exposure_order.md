---
summary: An unordered exposure history can pass an order-sensitive assembly comparison.
issue: MolI/allomt#79
status: resolved
opened: 2026-12-29
closed: 2026-12-29
severity: medium
verification: reproduced
area: [assembly_distributions, validation]
guard: tests/test_assembly_distributions.py::test_exposure_history_rejects_ambiguous_order
normative:
blocked_by: []
supersedes: []
---

# An unordered exposure history can pass an order-sensitive assembly comparison

## What

The [history reader](../../src/allomt/assembly_distributions.py#L22) converts a
set to an ordered history. This can make an arm eligible by accident.
See [#79](https://git.uibcdf.org/MolI/allomt/issues/79).

## How

Run from the root of [bdb29a7](https://git.uibcdf.org/MolI/allomt/src/commit/bdb29a7c3f4799eec0c386b47260c8b8711de296)
on CPython 3.14.10. [Audit #76](https://git.uibcdf.org/MolI/allomt/issues/76)

```bash
for seed in 1 3; do
PYTHONHASHSEED="$seed" PYTHONPATH=src python -B -S - <<'PY'
import allomt as a

state = a.AssemblyState("free", (("sample", 1),))
ctx = a.AssemblyDistributionContext(
    "sample", (state,), "buffer", "particle_fraction", "all particles"
)
def distribution(labels):
    row = a.AssemblyFraction("free", a.ThermodynamicQuantity(1, "dimensionless"))
    return a.AssemblyDistribution(ctx, labels, (row,), "toy")

for history in [("A", "B"), ("B", "A"), {"A", "B"}]:
    try:
        final = distribution(history)
        result = a.compare_assembly_responses(
            distribution(()), distribution(("B",)), distribution(("A",)), final
        )
        print(final.exposures, "accepted")
    except (TypeError, ValueError) as err:
        print(type(err).__name__, err)
PY
done
```

## Why

The final arm constructed from a set fails the background comparison at
seed 1. At seed 3 it passes as A followed by B. The same history reader
also feeds assembly activity, candidate selection and measurement planning.

## What was refuted

The two explicit tuples yield the expected acceptance and rejection
under both seeds. The decision depends on the supplied exposure sequence
in this [four-arm design](../assembly_distributions.md).

## Scope and exclusions

This is an input validation defect. Order is material even if two
experiments have the same measured endpoint. Retain repeated exposures.

## Acceptance criteria

Reject ambiguous sets and mappings before assigning history, exercise the
downstream consumers, and retain ordered histories and reversed-arm checks.
Add a regression in [test_assembly_distributions.py](../../tests/test_assembly_distributions.py).

## Resolution

The shared history reader now applies the same ordered-input check
as other scientific axes. The guard rejects sets, frozen sets and
mappings independently of hash iteration order. The neighboring test
preserves repeated labels in an ordered iterator. The [downstream
test](../../tests/test_assembly_measurement_planning.py) covers activity,
selection and planning records before any evidence match.
[Controls and limits](../decision_boundaries.md#assembly-history)
