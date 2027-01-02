---
summary: Qualify dimer cooperativity, matched energetic contrasts and three portable entry workflows.
issue: MolI/allomt#102
status: resolved
opened: 2027-01-01
closed: 2027-01-01
severity: medium
verification: reproduced
area: [thermodynamics, validation]
guard: tests/test_cooperativity_and_energetics.py::test_matched_energetic_closure_and_corrected_pdz3_signs
normative:
blocked_by: []
supersedes: []
---

# Complete the cooperativity and energetics work package

## What

Extend the CAP comparison to point and bounded coupling, finite ligand
exposure and occupancy-based inference. Add matched ITC contrasts
and executable first-use workflows. Refresh the receiving evidence.

## How

Use the two-site polynomial and the equivalent independent-site null
to interpret the fitted stepwise constants. Compare an explicitly
matched set of binding conditions, test printed calorimetric closure,
and record source-specific attribution. [Executed milestones](../cooperativity_energetics.md)

## Why

The CAP association factor is recovered from each modeled occupancy
distribution. Taking total ligand as free overstates the doubly occupied
population. Two CRIPT assays agree on the entropy penalty at the
given inputs. The KKETAV comparison has the opposite point entropy sign.

## What was refuted

Site equivalence and independence cannot together reproduce the CAP
fit. Unequal independent sites produce the same occupancy polynomial.
Changing the corrected phosphorylation entropy signs fails both
closure checks. Transfer to a different peptide and construct cannot
be justified from the CRIPT contrast alone.

## Scope and exclusions

The CAP total exposures are constructed scenarios. The reported
PDZ3 uncertainties are carried as sensitivity inputs. Installed package,
full-suite and provider qualification retain their separate owning issues.
The [three entry workflows](../getting_started_cases.md) verify source
execution outside the checkout.

## Acceptance criteria

Verify the numerical and attribution guards, publish the tutorial and
receipt, and record remaining receiving inputs under their existing
owners.
