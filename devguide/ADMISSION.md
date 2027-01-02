# Admission and bootstrap status

AlloMT is registered as a primary, active, incubating scientific Python component.
Central admission and eight guide-consumer relationships were published in
[`adaef199b74c6da72ca43c21401c245990c70727`](https://github.com/uibcdf/molsyssuite/commit/adaef199b74c6da72ca43c21401c245990c70727)
under [MolSysSuite #202](https://github.com/uibcdf/molsyssuite/issues/202).
R03 independently verified that commit and the current registry. The official post-admission
generator now succeeds with published `policy-v1.6.0`; its exact automatic caller
and identity badges are integrated without replacing the existing source.
[AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1) tracks the
remaining checks. See the [January 2 status](#kinetic-source-and-pause-checkpoint-2027-01-02)
for the latest hosted observations on the scientific source.

The earlier source-candidate observations below retain their original scope.
They must not be read as a current claim that registration is absent.

## Source provenance

The initial candidate used the official Python component template and instruction
renderer from central commit `e4d97ba1ac5341aa2d1cd50b56096098e59bb940`.
Engineering values were read from the genuine local immutable `policy-v1.5.12`
snapshot. The MIT license and its notice are retained from that source.

The accepted-member generator was attempted against that clean central checkout:

```text
bootstrap_component.py ... --repository uibcdf/allomt ...
exit 2: 'uibcdf/allomt' must be registered in suite.toml first
```

That original attempt did **not pass**. Template files were rendered as a
pre-admission source candidate; this preparation did not insert a member or
invent an admission SHA. The successful post-admission generation is recorded
below. The original Git history and owner-authored scope documents are retained.

## Local adaptations

- Concrete AlloMT purpose, scientific scope, ownership map and issue routes.
- Explicit English guidance and Diego's authorization for direct AlloMT pushes;
  owning issues are the normal route in other UIBCDF repositories.
- Byte-identical provider guides received from immutable upstream snapshots via
  the central synchronizer's `process` operation and proposed guide relationships.
  The relationships were subsequently accepted centrally; original provenance is in
  [the source receipt](validation/bootstrap_sources.json).
- All canonical guide paths excluded explicitly from local Ruff ownership.
- Full source reporting/import tests; routine Linux Python 3.14 CI and
  scheduled/manual Linux 3.11–3.14 lanes, following the starter.
- The original frozen caller was manual. The current exact generated caller
  uses `policy-v1.6.0` on push/PR/manual events. AlloMT is registered in that
  frozen snapshot, so a dispatch-time admission input is unnecessary. The
  genuine original central admission is retained above; ordinary source CI
  remains distinct from actual member-policy execution.

## Guide and policy observations at R03

The concurrent AlloMT commit
[`0d3698b`](https://github.com/uibcdf/allomt/commit/0d3698b559d8c15b0d3a79abd99e7b5eba01e84e)
received updated canonical MolSysSuite guidance. It was preserved and integrated
before publishing R03. The initial bootstrap receipt is historical provenance,
not a claim that this later guide still has the original blob identity.

The central registry observed at
[`8f76336`](https://github.com/uibcdf/molsyssuite/commit/8f76336c25f2974ae632fd486b65c9ddd10fd4bd)
named `policy-v1.6.0` as current. At that round AlloMT's manual caller referenced
`policy-v1.5.12`. AlloMT #1 and the central rollout #201 tracked the receiving
work that followed.

## Official post-admission receiving — 2026-11-16

The real generator from published policy source
`698fbdfd4b0a53b6b7cc49815e1102cd9c117749` succeeds in an empty task-owned
stage after independently verifying the latest published target. Annotated
policy-v1.6.0 object `4d20cfc2e6d2aff783561410f23f69d660bca92e` retains that
peeled source. Its registry already includes AlloMT. No artificial admission
input, policy tag movement or new release is needed.

Reviewing the existing source against that stage preserves all scientific/design
records, package/tests and original provenance. Only the exact generated automatic
policy caller and four official identity badges are integrated. Five measured
conformance findings (four missing badges and old policy) become zero; the
independent latest-policy observation reports CURRENT. The registered official
synchronizer verifies all eight live canonical copies without edits.

The [source/input receipt](validation/policy_receiving_20261116.json) retains the
executed stage, rendered-file hashes, exact changes, bounded administrative
resource profile and published receptor identities. Two generated-stage tests
pass; final source/import/report checks remain distinct from post-publication
native gate receiving recorded in AlloMT #1. The compatibility target and routine
Python3.14 fixture are preserved; identity badges follow the actual frozen
registry rather than claiming a new public platform/Python admission.

## Receiving and qualification

Local qualification uses a temporary isolated Conda environment with only
`uibcdf` and `conda-forge` acquisition, Python 3.14.10, PytestReceptor 1.1.0,
Ruff 0.16.5, pytest 9.2.0, versioningit 3.3.0 and Setuptools 84.2.1. It is a
bootstrap fixture, not joint receiving into a shared daily-development profile.
Executed checks and hosted results are recorded under
[AlloMT #1](https://github.com/uibcdf/allomt/issues/1) and its
[local record](pending_proposals/component_bootstrap.md).

There is no claimed macOS/Windows support, scientific qualification, measured
coverage percentage, public package or release. Coverage applicability must be
reviewed when meaningful scientific production code exists; no percentage badge
is supplied by this import/reporting scaffold.

## Remaining member receiving route

Central registration and the real current official generated caller are received.
Post-publication exact-source source/policy jobs retain their own native evidence
in AlloMT #1 and central #202/#201; configured events alone establish no execution.
The historical complete compatibility run remains tied to its original source.
Shared-workspace receiving and repository protection need owner-local evidence.
Discussions API/category/catalog observations remain in [the upkeep guide](discussions.md),
with UI/form receiving owned by AlloMT #4. Coverage applicability is reassessed
with the first scientific implementation; no percentage or predictor is claimed.
Keep those distinct scopes under AlloMT #1/#2/#4 without treating this admission
integration as a scientific, installed/public or whole-workspace qualification.

### Forgejo checks on 2026-12-02

The test extra and both Conda fixtures declare NetworkX for the graph tests.
The routine and matrix jobs run the communication workflow from the installed
package in the runner's temporary directory. On Linux x86-64 with Python
3.14.10, a fresh virtual environment passed the installed wheel check with
NetworkX 3.7 and passed all 161 tests with PytestReceptor 1.1.0 in CI mode.
[Installed check](../devtools/smoke_installed.py)

Forgejo accepted commit `ec8fbc972e561e41250de8ffe39aa4941732111e`. CI
reported `waiting`, and its quality and test jobs were pending. The repository
and MolI organization runner lists were empty at inspection. The instance
runner inventory and hosted Python matrix remain unverified.
[CI run 89](https://git.uibcdf.org/MolI/allomt/actions/runs/89)

The policy run reported failure with zero elapsed time and no recorded start.
The generated caller names `uibcdf/molsyssuite`. That path returned HTTP 404
on the Forgejo instance. The private `MolI/MolSysSuite` repository carries
`policy-v1.6.0` at the recorded central commit and contains the workflow file.
Forgejo 15 requires a public target for cross-repository reusable workflow calls.
The hosted gate depends on confirming runner availability and a supported
policy distribution route under AlloMT #1 and the central policy owners.
[Policy run 90](https://git.uibcdf.org/MolI/allomt/actions/runs/90) ·
[Forgejo 15 reusable workflow contract](https://forgejo.org/docs/v15.0/user/actions/reference/#jobsjob_iduses) ·
[AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1)

### Pre-pilot checkpoint, 2026-12-05

The scientific baseline's routine CI run was waiting and the reusable
policy run failed. Forgejo listed no runners at repository or organization
scope and reported `main` as unprotected. Instance runner availability and
a supported route for the generated policy are still open with their owners.
The local checkpoint checks and hosted results have separate records.
[Baseline CI](https://git.uibcdf.org/MolI/allomt/actions/runs/143) ·
[Baseline policy](https://git.uibcdf.org/MolI/allomt/actions/runs/144) ·
[December 5 checkpoint](https://git.uibcdf.org/MolI/allomt/src/commit/474b39fa7881d54bdcf1b893df214565247c3edc/devguide/CHECKPOINT.md) ·
[Forgejo coordination](https://git.uibcdf.org/MolI/MolI-git/issues/9)

### Post-pilot check, 2026-12-26

For the [tested source](https://git.uibcdf.org/MolI/allomt/src/commit/a2af8ce93809be37d9e2e95414d2c06001748395),
Forgejo reported the original [CI run](https://git.uibcdf.org/MolI/allomt/actions/runs/164)
and subsequent [run 166](https://git.uibcdf.org/MolI/allomt/actions/runs/166)
and [run 167](https://git.uibcdf.org/MolI/allomt/actions/runs/167) as cancelled.
The [policy run](https://git.uibcdf.org/MolI/allomt/actions/runs/165) failed.
The December 14 observation of waiting CI was an earlier state.
The [local verification](archive/post_pilot_checkpoint.md) covers the
development environment. Hosted execution and the remaining member
checks stay open under [AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1).

### Project audit check, 2027-01-01

For the [R22 scientific source](https://git.uibcdf.org/MolI/allomt/src/commit/3e198ab3fe79eef2200be69ec2f7d9307242d555),
Forgejo reported [CI #289](https://git.uibcdf.org/MolI/allomt/actions/runs/289)
waiting and [policy #290](https://git.uibcdf.org/MolI/allomt/actions/runs/290)
failed with no recorded start. The shared profile executed the audit's
focused tests from source. The installed smoke rejected the checkout path
in that profile, so exact-revision installed qualification remains open
under [AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1).
[Audit execution scope](PROJECT_AUDIT.md#software-and-reproducibility)

### Cookbook workflow checkpoint, 2027-01-01

The [cooperativity and energetics receipt](validation/cooperativity_energetics/manifest.json)
records three worked examples executed with the shared development
profile outside the checkout. The interpreter still imports the editable
source, as identified by the isolated smoke. Clean installation and
complete-suite qualification remain open under [AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1).

### Kinetic source and pause checkpoint, 2027-01-02

For the [kinetic scientific source](https://git.uibcdf.org/MolI/allomt/src/commit/38038d8a907016b7fee7ddee9062e9cfbdc164e6),
Forgejo reported [CI #299](https://git.uibcdf.org/MolI/allomt/actions/runs/299)
waiting and [policy #300](https://git.uibcdf.org/MolI/allomt/actions/runs/300)
failed. Both had placeholder start and stop times. The
[kinetic run receipt](validation/binding_kinetic_evidence/manifest.json)
contains the 86 focused source tests and reproduced cases.

The [pause receipt](validation/pause_checkpoint_20270102.json) records
bounded restart checks and preserved files. The shared interpreter
still uses editable source, with installation metadata in the shared
environment. Clean installed qualification, the complete suite and a
verified hosted execution remain open under
[AlloMT #1](https://git.uibcdf.org/MolI/allomt/issues/1).
