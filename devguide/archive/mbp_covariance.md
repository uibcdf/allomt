---
summary: Test whether probe and protein motion can jointly account for the MBP widths.
issue: MolI/allomt#48
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [mechanics, validation]
guard: tests/test_mbp_covariance.py
normative: devguide/mbp_covariance.md
blocked_by: []
supersedes: []
---

# What correlations would the MBP reporters require?

## What

[AlloMT #48](https://git.uibcdf.org/MolI/allomt/issues/48) follows
[#41](https://git.uibcdf.org/MolI/allomt/issues/41) and the
[probe mobility study](../mbp_labels.md). Compare the measured widths
with a chemistry-specific model and examine the assumption that the
backbone and label contributions to a distance are independent.

## How

Read the gold curves in Figure 1C of
[Gordon et al.](https://doi.org/10.1016/j.bpj.2024.01.034).
Compare their integrated transfer efficiencies with the separate
predictions plotted in Figure 8A. Keep the single-phenanthroline
complex at another pair out of the comparison. Treat kernel smoothing
explicitly. Use the [protocol](../validation/mbp_covariance_protocol.json)
to bound the magnitude of correlation for a common backbone scale
between states. Check equal and variable correlations separately.

## Why

The earlier [forecast](../mbp_probe.md) and geometric model both
underestimate the observed broadening. A variance ratio alone loses
the absolute width information needed to constrain covariance.

## What was refuted

The [independent mixture](../mbp_labels.md#can-backbone-motion-make-up-the-difference)
cannot explain the measured ratios under the earlier assumptions.
Neither the sign of the mean shift nor a scalar efficiency fixes a width.

## Scope and exclusions

Use the archived MolSysMT geometry and ElastNetMT ratios. Retain their
identity and units. Keep the fluorophore modelling and measurements
distinct. This study uses published curves and known experimental
results, with no new engine or SthK data.

## Acceptance criteria

Check the original panels, report the available and missing evidence
per chemistry, derive attainable bounds, retain synthetic controls and
publish a standard-library replay with tests and an execution record.

## Result

The [study](../mbp_covariance.md) reproduced the two plotted Ru
efficiency predictions within 0.0005 from the corresponding distance
curves. The width ratio was about 0.919. A constant correlation fails
even after removing the smoothing variance and allowing for graphical
error. The minimum required magnitude in at least one state across
these Ru comparisons is about 0.54. The data require an increase
under this model and allow both correlations to be negative.

The [tests](../../tests/test_mbp_covariance.py) reconstruct both
widths, guard constant and changing correlations, and demonstrate
that distinct distributions can reproduce one Fe efficiency.
The [execution record](../validation/mbp_covariance_execution.json)
includes a separate integration and optimisation check. Joint motion
and independent experimental transfer remain open under #41.
