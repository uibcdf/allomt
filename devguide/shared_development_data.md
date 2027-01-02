# Shared development data

## Where development files belong

- Keep work intended for version control in the checkout and commit it to
  `main` or a temporary Forgejo branch. This includes source, documentation,
  portable fixtures and compact provenance. Use a branch available on Forgejo
  when handing off unfinished work to another developer.
- Store reusable development data and artifacts kept outside Git in the shared
  data root. Reference their locations and checksums in the owning protocol or
  receipt so another checkout can use the same files.
- Keep regenerable, disposable files local when they serve a single checkout
  or run. Remove them after their last use, following the
  [closeout procedure](#close-out-builds-caches-and-environments).

## Shared data root on Ixtlilton

On Ixtlilton, AlloMT's shared development data root is
`/fast_data_2/MolI/allomt/local_data/`. It uses the same project group
(`moli-users`) as the other MolI repositories. Directories have set-group-ID
and group access (`2770`). Stored files have group read and write access
(`0660`). Keep new retained data under that root and use `umask 0007` for
new group-accessible files.

| Relative path | Contents |
| --- | --- |
| `structures/` | Pinned PDB and mmCIF files for the 1TCD/1SUX and PTP1B cases, design and holdout panels, [interface panel](validation/interface_site_protocol.json), [subunit recall study](validation/subunit_recall_protocol.json), [Aurora A and TPX2](validation/aurora_a_partner_execution.json), [PDZ3 mutations](validation/pdz3_partner_execution.json), [MBP and maltose](validation/mbp_maltose_execution.json), [A2A and mini-Gs](validation/a2a_minigs_execution.json) and M4 replay, including the IUE component dictionary. |
| `trajectories/` | [PDZ2 AMBER archive and checksum](pdz2_sampling.md#full-trajectory-replay) for the sampling checks. |
| `replays/` | Exact retained reports and artifacts, including the M4 installed design handoff runs and the wheels identified by execution receipts. |
| `references/` | Pinned primary-source PDFs for equilibrium coupling, the [MBP calibration](validation/mbp_maltose_execution.json) in PDF and XML, the [held-out probe measurements](validation/mbp_probe_execution.json) and [probe chemistry comparison](validation/mbp_covariance_execution.json) in PDF and the [A2A competition study](validation/a2a_minigs_execution.json) in XML. |
| `SHA256SUMS` | Integrity inventory for the retained snapshot, using paths relative to the data root. |

The [conformer cases](conformer_stiffness.md#reproduce-the-four-molecular-cases)
pin the uncompressed PDZ2 inputs `structures/7QCX.pdb` and
`structures/7QCY.pdb` separately from the earlier inventory snapshot.
AlloMT maintains these two inputs while the [#69 regression](https://git.uibcdf.org/MolI/allomt/issues/69)
uses them. Recheck them upon an input revision or retirement of that test.

AlloMT also retains `trajectories/pdz2-dryad-3r2280gf2/md-trajectories.zip`
and reuses `structures/7QCX.pdb` for [#70](https://git.uibcdf.org/MolI/allomt/issues/70).
The [replay](pdz2_sampling.md#full-trajectory-replay) pins both digests
separately from the historical inventory. Review the archive and continued
need for the reference when the dataset changes or this test is retired.
Keep only the original ZIP in the shared trajectory directory.

The [SthK receipt](validation/sthk_execution.json) inventories the
16 PDB inputs in `structures/` and the article XML and Figure 4 and 6
workbooks in `references/sthk/`. Use only the structures for the
[eligibility replay](sthk.md#reproduction). The workbooks contain
experimental outcomes.

The [HiSiaP and SBD2 receipt](validation/remote_reporters_execution.json)
identifies four structures and the article XML and supplementary PDF
in `references/remote_reporters/`. The [mechanical comparison](remote_reporters.md)
uses only the PDB files. Preserve the outcome masking when consulting
the publication.

The [remote pair scan](remote_pairs.md#reproduction) reuses those
four structures. Its [receipt](validation/remote_pairs_execution.json)
records the compressed file and uncompressed content hashes for
`replays/remote_pairs/all_pairs.csv.gz`. The table holds the B, I
and C variances for each pair and cutoff on every occupied map.

The [ligand response replay](ligand_response.md#reproduction) uses
the same four PDB files for coordinate verification. Its
[response norms](validation/ligand_response_norms.json) are in Git.
The replay requires neither the projection table nor the article.
The [stiffness control](trace_control.md#reproduction) uses those same
structures and adds only [compact norms and variances](validation/trace_control_norms.json)
in Git.

The [January 2 pause receipt](validation/pause_checkpoint_20270102.json)
records the verification of the historical ledger and seven later
case manifests. The clone closeout preserves the redundant packaging
metadata and cached receptor summary in
`replays/pause-checkpoints/2027-01-02/`. Review that snapshot when the
shared development installation is refreshed.

The owning protocols and receipts in [validation/](validation/) provide the
input identities and expected hashes. Use the shared structures with existing
example arguments. Set the shell variable to a local copy of the required inputs
when running on another host. Files from the RCSB PDB preserve the specified
filenames and format. The IUE definition is distributed via the RCSB chemical
component dictionary.

```bash
allomt_data_root=/fast_data_2/MolI/allomt/local_data
(
    cd "$allomt_data_root" && sha256sum --check --quiet SHA256SUMS
) && (
    allomt_run_root=$(mktemp -d) || exit
    trap 'rm -rf -- "$allomt_run_root"' EXIT
    PYTHONDONTWRITEBYTECODE=1 python examples/replay_tctim_handoff.py \
        --structures "$allomt_data_root/structures" \
        --output "$allomt_run_root/tctim"
)
```

The smoke replay removes its scratch output on exit. Use an explicit
output path for runs whose results you need to retain.
Retain only inputs and artifacts that developers need to reuse or that support
a reproducibility receipt. Record the source, hash and path relative to the
data root in the owning protocol or receipt. Preserve the bytes at paths
already cited by a receipt and use a new path for a revised file. Lightweight
test fixtures and compact provenance remain in Git, allowing CI and other
hosts to run their normal checks independently of the shared mount.

The site profile covers the allocation of local scratch and compute capacity.
[MolI-Infraestructura Ixtlilton profile](https://git.uibcdf.org/MolI/MolI-Infraestructura/src/branch/main/operations/ixtlilton-local-ci.md)

## Close out builds, caches and environments

Use the approved shared development environment for routine work. When a
build, compatibility check or reproduction needs an isolated Conda or virtual
environment, put it under an owned, site-appropriate scratch directory.
Record its path, purpose and last required use in the working record if it
will span tasks. Keep required receipts, exact wheels and retained scientific
outputs where their owners can find and verify them.

At task closeout, after success or failure, check the specific paths for
tracked or user-maintained contents, ownership and active use. Retire the
task's disposable build output, cache directories and one-off environments
after their last required use. Remove a disposable Conda prefix through Conda
after deactivating it. Review `build/`, Python bytecode, and the pytest and
Ruff caches in the clone when they were created by the task or are explicitly
in scope for a cleanup. Preserve the shared development environment and the
metadata of active editable installations. Record the disposition of
nontrivial resources in the owning issue and give retained resources an owner
and a review trigger.

Short checks can avoid regenerating caches:

```bash
ruff check --no-cache .
ruff format --check --no-cache .
PYTHONDONTWRITEBYTECODE=1 python -m pytest --receptor=llm \
    -p no:cacheprovider tests/test_reporting_protocol.py
```

Use the shared data root for retained inputs and validation artifacts, and
keep transient build and test files in scratch. A replay collection may have
its own checksum manifest for additions to the original shared snapshot.
Validate those manifests from the shared data root.
[MolSysSuite temporary-resource policy](https://github.com/uibcdf/molsyssuite/blob/main/devguide/temporary_resources.md)
