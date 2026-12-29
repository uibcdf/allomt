---
summary: Compare pair-specific current flow and product-ranked paths on the same contact network.
issue: MolI/allomt#82
status: resolved
opened: 2026-12-29
closed: 2026-12-29
severity: medium
verification: reproduced
area: [communication, validation]
guard: tests/test_communication_flow.py::test_product_and_current_favor_different_branches
normative:
blocked_by: []
supersedes: []
---

# Flow through alternative allosteric routes

## What

[AlloMT #82](https://git.uibcdf.org/MolI/allomt/issues/82) asks how two
communication hypotheses rank equally long paths with a common relay.
The [audit](../CAPABILITY_AUDIT.md) found no incremental discrimination
from the full paths in the five original Abl deposits.

## How

Solve for unit current between two declared representatives with conductance
equal to the absolute contact correlation. Compare the edge currents with
the existing product-based path ranking on identical inputs.

## Why

A path product and a current share use different properties of the
network. Their disagreement can nominate discriminating observations.

## What was refuted

The shared terminal edge alone cannot distinguish the two branches of
this control. Neither criterion establishes physical propagation.

## Scope and exclusions

A fixed pair, one representative per group, prepared contacts and
correlations. The study does not fit a trajectory or test a biological
intervention. No molecular label is opened.

## Acceptance criteria

Check the predicted 9/19 and 10/19 shares, the contact-only tie and the
unit relay. Preserve mapped identities, invalid inputs, disconnection and
credit for the calculation actually performed. Document the interpretation.

## Outcome

The [control and reproduction instructions](../communication_flow.md)
record both products, the unit-weight baseline and the predicted split.
The guard evaluates the same network with both public operations. It
asserts the order by product, each contact current and the current
through the common relay. Replacing either calculation with the other's
ranking would fail the comparison. Additional checks cover all ten
endpoint pairs on a cross-linked network, explicit disconnection,
conservation and [method credit](../scientific_credit.md#which-references-appear).
The [independent prediction study](../CAPABILITY_AUDIT.md#proposed-work-order)
remains open.
