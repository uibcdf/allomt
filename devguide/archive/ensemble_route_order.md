---
summary: An unordered atom selection can be interpreted as a fixed path.
issue: MolI/allomt#80
status: resolved
opened: 2026-12-29
closed: 2026-12-29
severity: medium
verification: reproduced
area: [ensemble_routes, validation]
guard: tests/test_ensemble_routes.py::test_reject_ambiguous_paths_before_consuming_frames
normative:
blocked_by: []
supersedes: []
---

# An unordered atom selection can be interpreted as a fixed path

## What

[Route preparation](../../src/allomt/ensemble_routes.py#L474) accepts a set of nodes
as an ordered path. Iteration order then determines which contacts are
required. See [#80](https://git.uibcdf.org/MolI/allomt/issues/80).

## How

Run from the root of [bdb29a7](https://git.uibcdf.org/MolI/allomt/src/commit/bdb29a7c3f4799eec0c386b47260c8b8711de296)
on CPython 3.14.10. [Audit #76](https://git.uibcdf.org/MolI/allomt/issues/76)

```bash
PYTHONPATH=src python -B -S - <<'PY'
import allomt as a
ref = a.ReceptorContext("toy", "domain", (0, 1, 2, 3))
frame = a.RouteContactFrame(0, ((0, 2), (2, 1), (1, 3)))
ens = a.RouteContactEnsemble(ref, (0, 1, 2, 3), (frame,), "edges", "unit")
path = (0, 2, 1, 3)
for route in (path, iter(path), set(path), dict.fromkeys(path)):
    result = a.compare_ensemble_routes(
        {"m": ens}, reference=ref, routes={"via": route}
    )
    support = result.ensembles["m"].route_support["via"]
    print(result.routes["via"], support.support_in_observed)
PY
```

## Why

On the audited interpreter the set produces 0 → 1 → 2 → 3 with zero
support. The declared route 0 → 2 → 1 → 3 has support one in the only
frame. Other set orders could invent other adjacencies. A mapping
silently contributes its keys.

## What was refuted

The tuple and the ordered iterator agree. All four atoms were observed.
Missing coordinates, weights and contact thresholds play no role.

## Scope and exclusions

Reject inputs lacking explicit path order. Unordered selections remain
appropriate where the question only concerns membership.

## Acceptance criteria

Use the [ordered input check](../../src/allomt/_private/validation.py) or an
equivalent contract. Preserve ordered generators, reject ambiguous path
containers before frame consumption and check individual and family support.
Add a regression in [test_ensemble_routes.py](../../tests/test_ensemble_routes.py).

## Resolution

The route reader checks order before mapping atoms or visiting any
frames. The guard rejects sets, frozen sets and mappings, then reuses
the untouched stream with an ordered iterator. The resulting route and
its family both have full support on the intended three contacts.
[Controls and limits](../decision_boundaries.md#path-order-and-correlation-type)
