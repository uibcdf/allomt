---
summary: Test interface recovery across the deposited tafamidis positions in 3TCT.
issue: MolI/allomt#40
status: active
opened: 2026-12-26
closed:
severity: medium
verification: inspected
area: [site-recovery, validation]
guard:
normative:
blocked_by: []
supersedes: []
---

# Dependence on the deposited tafamidis position

## Question

The [distance comparison](../interface_distance.md) used alternate A
of 3MI C 128 in 3TCT. At 4 Å raising the minimum from one hit to 75%
per subunit changed the best 1F41 match from rank three to four.
[AlloMT #40](https://git.uibcdf.org/MolI/allomt/issues/40) asks whether
that decision persists across the deposited ligand positions. The
original result was known when the question was chosen.

## Plan fixed before scoring the other positions

The [protocol](../validation/tafamidis_poses_protocol.json) records
the coordinate inspection. Compare by heavy-atom name in the deposited
assembly frame without superposition. All 20 atoms must agree within
the stated per-coordinate tolerance for two records to represent
the same position. Verify the four pairs of coincident records and
the two pairs related by assembly operator 2. Keep both alternate
positions per environment for sensitivity. Count one family. Never
weight decisions by the reported occupancy of 0.25.

Use the archived structures, frame zero and the four chain maps from
[#38](../subunit_recall.md). Resolve the ligand alternate location with
MolSysMT while keeping the protein coordinates fixed. Measure heavy-atom
contacts for each of the eight records separately at 3.5, 4 and 4.5 Å
without periodic images. Verify coincident records agree. Check how
contacts change under the assembly chain exchange. Preserve differences
between environments. Never merge ligand instances or symmetry copies.

Score the four coordinate positions separately on the same 30 frozen
1F41 pockets and geometry ranks. Retain the two declared sides of each
environment. Missing a side makes a reference unresolved. Require each
additional contacting side as well. Use the 50% mapping floor, all five
recall rules, maximum positive Jaccard after filtering, ties and top
three from [#39](../interface_distance.md).

## Endpoints and acceptance

The switch persists at a distance only if all four positions resolve
and the one-hit and 75% rules give best ranks three and four respectively
for each. Compare the full grid for changes in pocket, rank and outcome.
Track which reference residues explain differences after declaring
the chain correspondence. Distinguish orientation within an environment
from the two environments. Preserve the original C_A result at every
distance. Provide a portable replay, coordinate verification, source
identities and regression tests. These are structural sensitivity checks
within one system. They cannot establish independent replication,
relative pose probabilities, binding energies or functional effects.
