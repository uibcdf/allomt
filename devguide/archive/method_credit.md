---
summary: Record literature methods, executed software and data sources with optional Ackredit.
issue: MolI/allomt#59
status: resolved
opened: 2026-12-27
closed: 2026-12-27
severity: medium
verification: reproduced
area: [attribution, methods]
guard: tests/test_method_credit.py
normative: devguide/scientific_credit.md
blocked_by: []
supersedes: []
---

# Method credit at the point of use

## What

[AlloMT #59](https://git.uibcdf.org/MolI/allomt/issues/59) records
the researcher's instruction to credit literature approaches with
[Ackredit](https://git.uibcdf.org/MolI/ackredit).

## How

Review the sources behind the ensemble, fluctuation and kinetic
comparisons, and the published criteria for thermodynamic cycles and
contact-weighted routes. Keep verified references offline and attach
them to completed results. Contribute to application-owned captures
when requested.

## Why

The baseline at `c671d0f` preserved some incoming provider references.
The recent AlloMT operations documented their scientific rationale
without contributing their own bibliography to a workflow.

## What was refuted

A study motivating a question does not establish that the implementation
uses its procedure. A path weighting rule can be shared with WISP while
NetworkX performs a different search. The Aurora A papers contribute
data only to the replay that supplies their rates.

## Scope and exclusions

This is a client integration in AlloMT. Keep the numerical contracts
and optional provider boundary. No claim of complete historical coverage,
provider release qualification or new required dependency.

## Acceptance criteria

- Verify offline records against original sources. Separate roles.
- Check real enclosing captures, reuse, empty outcomes, failure,
  genuine absence, fresh import, reading and version preservation.
- Document how to obtain a bibliography and how to add a method.

## Outcome

[Five operations and a transient prediction](../scientific_credit.md)
retain detached records. The control workflow has three unique works.
Including the Aurora A exchange replay adds the two measurement studies.
The equilibrium replays recognize the M4 study and the article behind
the Aurora A figure DOI. After removing the new attribution field, all
three equilibrium cycle reports matched the results from `c671d0f`.

The [method tests](../../tests/test_method_credit.py) cover the real
Ackredit session, reused references, a fresh reader and failures. The
[route test](../../tests/test_communication.py) distinguishes the
single-path and alternative searches, including an empty graph outcome,
and records the actual NetworkX version. The [example](../../examples/cite_methods.py)
exports the session bibliography without a network request.

The development run used local Ackredit 0.12.2+6.g7b4814d,
DepDigest 0.15.2+7.g60179c1 and SMonitor 0.23.0+7.g0319f65.
DepDigest's audit found no top-level imports of those optional tools.
The environment reported AlloMT distribution metadata 0.1.0+65.gb6039b8.
The owning issue records the separate source revision used for execution.
The source client makes no installed-package or cross-version claim.
