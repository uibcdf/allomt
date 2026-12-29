---
summary: Exactly equivalent Kd ratios can fail reciprocal closure.
issue: MolI/allomt#78
status: open
opened: 2026-12-29
closed:
severity: medium
verification: reproduced
area: [thermodynamic_coupling, validation]
guard:
normative:
blocked_by: []
supersedes: []
---

# Exactly equivalent Kd ratios can fail reciprocal closure

## What

Both binding directions have a ratio of 1/4 and exact point bounds.
The comparison reports an inconsistent cycle when one reference changes
scale. See [#78](https://git.uibcdf.org/MolI/allomt/issues/78).

## How

Run from the root of [bdb29a7](https://git.uibcdf.org/MolI/allomt/src/commit/bdb29a7c3f4799eec0c386b47260c8b8711de296)
on CPython 3.14.10. [Audit #76](https://git.uibcdf.org/MolI/allomt/issues/76)

```bash
PYTHONPATH=src python -B -S - <<'PY'
import allomt as a
Q = a.ThermodynamicQuantity
ctx = a.BindingCycleContext("toy", "buffer", Q(300, "K"), "1 mol/L")
def kd(ligand, partner, value):
    return a.ConditionalBinding(
        ctx, ligand, partner, "dissociation_constant",
        Q(value, "mol/L", (value, value)), "exact control",
    )

for x, y in [(1e-6, 1e-6), (1e-6, 1e-8), (1e-8, 1e-6), (1e-6, 1e-5)]:
    result = a.assess_thermodynamic_coupling(
        ctx, probe="A", modulator="B",
        observations=[kd("A", None, x), kd("A", "B", x / 4),
                      kd("B", None, y), kd("B", "A", y / 4)],
    )
    print(x, y, result.cycle_residual.value, result.closure)
PY
```

## Why

The middle two rows yield residuals of opposite signs with magnitude
8.881784197001252e−15 kJ/mol and an `inconsistent` decision. Both outer rows
give zero and `within_tolerance`. [Subtracting rounded logarithms](../../src/allomt/thermodynamic_coupling.py#L157)
can give scale-dependent results at the default zero closure tolerance.

## What was refuted

The chosen division by four is exact in binary. Swapping the two paths
reverses the residual. Replaying [M4 and Aurora A](../thermodynamic_coupling.md)
preserved the respective missing and unresolved outcomes. Neither is
an exact reciprocal control.

## Scope and exclusions

Cover Kd ratios and their propagated interval decisions. Leave the
user's experimental tolerance under the user's control.

## Acceptance criteria

Equivalent ratios must give zero closure regardless of scale or ligand
order. Retain sensitivity to real differences, enclosing intervals, accuracy
near unity and finite behavior across extreme representable inputs.
Add a regression in [test_thermodynamic_coupling.py](../../tests/test_thermodynamic_coupling.py).
