# Shared development data

On Ixtlilton, AlloMT's shared development data root is
`/fast_data_2/MolI/allomt/local_data/`. It uses the same project group
(`moli-users`) as the other MolI repositories. Directories have set-group-ID
and group access (`2770`). Stored files have group read and write access
(`0660`). Keep new retained data under that root and use `umask 0007` for
new group-accessible files.

| Relative path | Contents |
| --- | --- |
| `structures/` | Pinned PDB and mmCIF files for the 1TCD/1SUX and PTP1B cases, design and holdout panels, and the M4 replay, including the IUE component dictionary. |
| `replays/` | Exact retained reports and artifacts, including the M4 installed design handoff runs and the wheels identified by execution receipts. |
| `references/` | Pinned primary-source PDFs for the equilibrium coupling replays. |
| `SHA256SUMS` | Integrity inventory for the retained snapshot, using paths relative to the data root. |

The owning protocols and receipts in [validation/](validation/) provide the
input identities and expected hashes. Use the shared structures with existing
example arguments. Set the shell variable to a local copy of the required inputs
when running on another host. Files from the RCSB PDB preserve the specified
filenames and format. The IUE definition is distributed via the RCSB chemical
component dictionary.

```bash
allomt_data_root=/fast_data_2/MolI/allomt/local_data
(cd "$allomt_data_root" && sha256sum --check --quiet SHA256SUMS)
allomt_run_root=$(mktemp -d)
python examples/replay_tctim_handoff.py \
    --structures "$allomt_data_root/structures" \
    --output "$allomt_run_root/tctim"
```

Write routine outputs to the site-appropriate scratch path for each run.
Retain only inputs and artifacts that developers need to reuse or that support
a reproducibility receipt. Record the source, hash and path relative to the
data root in the owning protocol or receipt. Preserve the bytes at paths
already cited by a receipt and use a new path for a revised file. Lightweight
test fixtures and compact provenance remain in Git, allowing CI and other
hosts to run their normal checks independently of the shared mount.

The site profile covers the allocation of local scratch and compute capacity.
[MolI-Infraestructura Ixtlilton profile](https://git.uibcdf.org/MolI/MolI-Infraestructura/src/branch/main/operations/ixtlilton-local-ci.md)
