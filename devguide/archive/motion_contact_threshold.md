---
summary: Equal mean contact fractions can yield different graph edges.
issue: MolI/allomt#77
status: resolved
opened: 2026-12-29
closed: 2026-12-29
severity: medium
verification: reproduced
area: [motion_network, validation]
guard: tests/test_motion_network.py::test_inclusive_threshold_rounds_the_equal_run_mean_once
normative:
blocked_by: []
supersedes: []
---

# Equal mean contact fractions can yield different graph edges

## What

Two runs with one and seven hits lose an edge that four and four
retain at the same inclusive threshold. See [#77](https://git.uibcdf.org/MolI/allomt/issues/77).

## How

Run from the root of [bdb29a7](https://git.uibcdf.org/MolI/allomt/src/commit/bdb29a7c3f4799eec0c386b47260c8b8711de296)
on CPython 3.14.10. [Audit #76](https://git.uibcdf.org/MolI/allomt/issues/76)

```bash
PYTHONPATH=src python -B -S - <<'PY'
import allomt as a
ref = a.ReceptorContext("toy", "domain", (0, 1))
def run(name, count):
    return a.MotionRun(name, 10, (0, 1), ((0.5, 0.25), (0.25, 0.5)), {(0, 1): count})

for x, y in [(1, 7), (4, 4), (7, 1), (1, 6), (1, 8)]:
    result = a.build_motion_network(
        [run("a", x), run("b", y)], reference=ref,
        min_contact_fraction=0.4, provenance="boundary control",
    )
    print((x, y), result.contact_fractions, result.model.contacts)
PY
```

## Why

The first and third rows store 0.39999999999999997 and omit the edge.
The second stores 0.4 and includes it. The two bracketing controls give
0.35 and 0.45. [The implementation](../../src/allomt/motion_network.py#L144)
rounds each fraction before averaging. A single edge can disconnect a route.

## What was refuted

Permuting the runs leaves the discrepancy intact. The 642 minimum
occupancies and 6,512 individual occupancies retained in the [motion](../validation/pdz2_motion/edges.csv)
and [holdout](../validation/pdz2_holdout/edges.csv) tables have no entries
within two floating-point spacings of 0.75. Those tables omit some
discarded edges. No change in the PDZ2 result has been established.

## Scope and exclusions

Restrict the fix to equal-run contact aggregation and threshold decisions.
Preserve the declared weighting for unequal run lengths.

## Acceptance criteria

Compare with a once-rounded mean from integer counts. Exercise permutations,
zero support, unequal lengths and thresholds immediately on both sides of
the mean. Recheck downstream route and community controls.
Add a regression in [test_motion_network.py](../../tests/test_motion_network.py).

## Resolution

Each positive count is accumulated as an exact rational fraction of
its run length. An omitted count contributes zero. One conversion to
float at the mean gives all three 0.4 controls the same edge. The guard
compares both run orders at the inclusive and adjacent thresholds and
distinguishes unequal-length weighting from pooled frames.
[Controls and limits](../decision_boundaries.md#contact-frequency)
