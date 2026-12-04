---
summary: Centralize shared development data on Ixtlilton.
issue: uibcdf/allomt#21
status: resolved
opened: 2026-12-04
closed: 2026-12-04
severity: medium
verification: reproduced
area: [infrastructure, validation]
guard:
normative: AGENTS.md
blocked_by: []
supersedes: []
---

# Shared development data on Ixtlilton

## What

Keep one shared copy of retained AlloMT benchmark inputs and validation evidence.

## How

Verify input and receipt hashes, preserve shared project access and use the
existing example input arguments to read the shared structures. Keep portable
test fixtures in Git.

## Why

Reusable input and output files consume less storage when available to every
development checkout from the same location.

## Scope and exclusions

The AlloMT directory and its development guide own the layout. Provider-owned
datasets stay in their owning components.

## Acceptance criteria

Verify the complete migrated inventory and group access, and exercise an
existing molecular replay from the new directory.

## Evidence

Verified 193 files totaling 174,359,146 bytes against the shared inventory,
including 27 pinned structure and component files. The remaining files are
retained replay artifacts and two pinned source PDFs. Nineteen missing
structure files were obtained from RCSB and matched their protocol digests.
The directory tree inherited the `moli-users` group on the Ixtlilton mount,
with set-group-ID directories and no public access. Group membership includes
both maintainers.

The 1TCD/1SUX example read the inputs directly from the shared directory and
reproduced four native BTS hypotheses and the deposited-structure chemistry
control. Rehashed both ends immediately before removing 174 original scratch
duplicates totaling 163,831,420 bytes. The working clone contained local
caches and generated build output. Portable tests, compact execution
receipts and protocol records remain versioned in Git.

The initial shared inventory `SHA256SUMS` had SHA-256
`cc1ace41522ae4e60fcca6918b4c0c74b1ad91fa2758850f4135f0b3e1ce3acb`.
[Shared-data guide](../shared_development_data.md) ·
[AlloMT #21](https://git.uibcdf.org/MolI/allomt/issues/21)
