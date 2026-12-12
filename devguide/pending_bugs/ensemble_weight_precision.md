---
summary: Keep weighted route and pocket decisions stable under common rescaling.
issue: MolI/allomt#27
status: active
opened: 2026-12-11
closed:
severity: high
verification: reproduced
area: [ensemble-routes, site-selection]
guard:
normative:
blocked_by: []
supersedes: []
---

# Weighted support at inclusive limits

## Reproduction

On ten alternating fully observed frames, five support the route and all
have an available pocket. At commit `205384f`, changing every weight from
1 to 0.1 raised support from 0.5 to 0.5000000000000001 and changed an
inclusive maximum decision from `meets` to `fails`.

[Reproduction and scope](https://git.uibcdf.org/MolI/allomt/issues/27)

## Diagnosis

The relative weights and coverage are identical. Independent rounding of
the accumulated totals can affect both the route direction and the pocket
shortlist. Changing the biological threshold would mask the error.

## Acceptance criteria

Preserve decisions and coverage under reordering and common scaling,
distinguish genuine increases and decreases, and retain the bounds from
missing observations and the semantics of zero weights.
