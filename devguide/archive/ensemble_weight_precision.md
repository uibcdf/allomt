---
summary: Keep weighted route and pocket decisions stable under common rescaling.
issue: MolI/allomt#27
status: resolved
opened: 2026-12-11
closed: 2026-12-11
severity: high
verification: reproduced
area: [ensemble-routes, site-selection]
guard: tests/test_ensemble_site_selection.py::test_weight_scale_and_order_preserve_route_and_site_decisions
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

## Outcome

Route and site summaries now accumulate the supplied weights exactly and
compare fractions at floating-point precision. The guard checks the
direction, inclusive decision and route mask after rescaling. Perturbing
one weight by 1e-12 in either direction still changes the decision.
Separate controls retain a missing observation alongside a weight of
1e16 and test a difference near cancellation.
[Comparison rules](../ensemble_site_selection.md)

A follow-up control on 2026-12-11 found that applying a rounding allowance
at unity could admit an incompletely observed site. Exact zero and unit
limits now stay strict. Missing weights of 1e-16 and 1e-20 beside a unit
weight both leave complete support unresolved and fail the coverage floor.
