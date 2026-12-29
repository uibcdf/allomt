---
summary: Contact masks and numeric strings can become perfect path correlations.
issue: MolI/allomt#81
status: resolved
opened: 2026-12-29
closed: 2026-12-29
severity: low
verification: reproduced
area: [communication, validation]
guard: tests/test_communication.py::test_contact_strength_requires_real_non_boolean_entries
normative:
blocked_by: []
supersedes: []
---

# Contact masks and numeric strings can become perfect path correlations

## What

[Contact validation](../../src/allomt/communication.py#L157) calls `float` on
both entries before checking the correlation domain. See
[#81](https://git.uibcdf.org/MolI/allomt/issues/81).

## How

Run from the root of [bdb29a7](https://git.uibcdf.org/MolI/allomt/src/commit/bdb29a7c3f4799eec0c386b47260c8b8711de296)
on CPython 3.14.10 with NetworkX 3.7. [Audit #76](https://git.uibcdf.org/MolI/allomt/issues/76)

```bash
PYTHONPATH=src python -B - <<'PY'
import allomt as a
import networkx as nx
ref = a.ReceptorContext("toy", "domain", (0, 1))
for x in (True, "1", 0.5, 0.0, float("nan")):
    model = a.CommunicationModel(
        ref, (0, 1), ((0, 1),), ((1, x), (x, 1)), "control"
    )
    result = a.compare_communication_routes(
        {"m": model}, reference=ref, site_id="test", site_atoms=[0],
        functional_atoms=[1], graph_backend=nx,
    )
    print(repr(x), [r.evidence[0].cost for r in result.routes])
PY
```

## Why

Both `True` and `"1"` return a route of cost zero. A Boolean contact mask
can therefore produce the maximum possible step strength. The
[violin comparison](../../src/allomt/violin.py#L356) shares this input reader.

## What was refuted

The numerical controls give cost 0.6931471805599453 for 0.5 and no eligible
path for zero or paired NaN. A genuine numerical correlation of magnitude
one is valid.

## Scope and exclusions

Validate correlation types before conversion and the route threshold.
Leave the graph search, cost definition and paired-NaN treatment intact.

## Acceptance criteria

Reject Boolean and text entries in either direction. Cover numerical
array scalars, both unit signs, paired NaN and invalid thresholds. Test
the [violin consumer](../../tests/test_violin.py) as well.
Add a regression in [test_communication.py](../../tests/test_communication.py).

## Resolution

The shared reader checks both directions for real non-Boolean scalars
before conversion. The guard places each invalid scalar on both sides
in turn, paired with the number that would previously have matched it.
The route threshold uses the same finite-number rule as the violin
analysis. Additional controls cover unit magnitudes, undefined numerical
observations, array scalars and both graph consumers.
[Controls and limits](../decision_boundaries.md#path-order-and-correlation-type)
