"""Read the four deposited AMBER pairs for the PDZ2 sampling example."""

import hashlib
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from _conformer_sources import PDZ, verify_digest

ARCHIVE_SHA256 = "b6f9f271e950047c80b27658849bec5904d46cdb911cecd5146b1666b8c79c19"
SYSTEMS = {
    "crystal": ("pdz2-apo", "pdz2-pep"),
    "NMR": ("pdz2-apo-NMR", "pdz2-pep-NMR"),
}
PEPTIDE = "PHE ALA ASP SER GLU ALA ASP GLU ASN GLU GLN VAL SER ALA VAL".split()
CLOCK_PS = range(100510, 1000011, 500)
RUNS = range(1, 11)
REPORTERS = ("CA", "NZ")
BLOCKS = tuple(f"block_{i}_angstrom" for i in range(1, 7))


def segments(times, unit):
    """Locate resets first, then check each complete clock against the deposit."""
    if unit != "picosecond":
        raise ValueError("expected times in picoseconds")
    starts = [0] + [i for i in range(1, len(times)) if times[i] < times[i - 1]]
    if len(starts) != len(RUNS):
        raise ValueError("expected nine time resets")
    spans = list(zip(starts, starts[1:] + [len(times)], strict=True))
    expected = list(CLOCK_PS)
    for i, (start, stop) in enumerate(spans, 1):
        if list(times[start:stop]) != expected:
            raise ValueError(f"unexpected clock in run {i}")
    return spans


def domain_nodes(names, ids, ca, nz, *, reference=None, peptide=False):
    """Resolve the receptor by ordered groups. Each atom record is (group, atom)."""
    domain = names[:96]
    if (
        len(domain) != 96
        or names[96:] != (PEPTIDE if peptide else [])
        or list(map(int, ids)) != list(range(1, len(names) + 1))
        or (reference is not None and domain != reference)
        or (domain[8], domain[37], domain[71]) != ("VAL", "LYS", "LYS")
    ):
        raise ValueError("unexpected PDZ2 sequence or residue numbering")
    if [group for group, _ in ca] != list(range(len(names))):
        raise ValueError("expected one ordered C-alpha per residue")
    nodes = [atom for _, atom in ca[:96]]
    for group in (37, 71):
        found = [atom for g, atom in nz if g == group]
        if len(found) != 1:
            raise ValueError("missing or ambiguous lysine NZ")
        nodes.append(found[0])
    if len(set(nodes)) != 98:
        raise ValueError("repeated atom index")
    return nodes


def topology(path, **checks):
    import molsysmt as msm

    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    ids, names = msm.get(system, element="group", group_id=True, group_name=True)
    groups = msm.get(system, element="atom", group_index=True)

    def atoms(name):
        indices = msm.select(system, selection=f'atom_name=="{name}"')
        return [(groups[i], int(i)) for i in indices]

    nodes = domain_nodes(list(names), ids, atoms("CA"), atoms("NZ"), **checks)
    return list(names[:96]), nodes, len(groups)


def distances(xyz):
    import molsysmt as msm
    import numpy as np
    import pyunitwizard as puw
    from molsysmt.native import Structures

    frames = Structures(
        coordinates=puw.quantity(np.asarray(xyz, dtype=float), "angstrom")
    )
    # 95 consecutive C-alpha steps, two CA-NZ spans, then the two reporter pairs.
    result = msm.structure.get_distances(
        frames,
        selection=[*range(95), 37, 71, 37, 96],
        selection_2=[*range(1, 96), 96, 97, 71, 97],
        pairs=True,
        pbc=False,
        parallel=False,
        num_threads=1,
        use_gpu=False,
    )
    values = puw.get_value(result, to_unit="angstrom")
    if values.shape != (len(CLOCK_PS), 99) or not np.isfinite(values).all():
        raise ValueError("incomplete distance measurements")
    return values


def check_spans(system, run, shortest, longest, reach):
    if not (2.5 <= shortest <= longest <= 5.0 and 0 < reach <= 7.5):
        raise ValueError(f"check atom mapping or periodic images in {system} run {run}")


def run_rows(system, run, start, stop, values):
    steps = values[:, :95]
    shortest, longest, reach = steps.min(), steps.max(), values[:, 95:97].max()
    check_spans(system, run, shortest, longest, reach)
    for name, series in zip(REPORTERS, values[:, -2:].T, strict=True):
        means = series.reshape(len(BLOCKS), -1).mean(axis=1)
        yield {
            "system": system,
            "run": run,
            "first_frame": start,
            "last_frame": stop - 1,
            "first_ps": CLOCK_PS[0],
            "last_ps": CLOCK_PS[-1],
            "min_step_angstrom": f"{shortest:.6f}",
            "max_step_angstrom": f"{longest:.6f}",
            "max_reach_angstrom": f"{reach:.6f}",
            "reporter": name,
            "min_angstrom": f"{series.min():.6f}",
            "max_angstrom": f"{series.max():.6f}",
            **dict(zip(BLOCKS, (f"{x:.6f}" for x in means), strict=True)),
        }


def trajectory_runs(dataset, system, nodes, n_atoms, seen):
    import numpy as np

    time = dataset["time"]
    xyz = dataset["coordinates"]
    if (
        time.dimensions != ("frame",)
        or xyz.dimensions != ("frame", "atom", "spatial")
        or getattr(xyz, "units", None) != "angstrom"
        or xyz.shape != (len(time), n_atoms, 3)
    ):
        raise ValueError(f"unexpected coordinates or topology size in {system}")
    times = time[:]
    if np.ma.is_masked(times) or not np.isfinite(times).all():
        raise ValueError(f"invalid time in {system}")
    spans = segments(times.tolist(), getattr(time, "units", None))
    for run, (start, stop) in zip(RUNS, spans, strict=True):
        data = xyz[start:stop, :, :]
        if np.ma.is_masked(data) or not np.isfinite(data).all():
            raise ValueError(f"invalid coordinates in {system} run {run}")
        coordinates = np.asarray(data)[:, nodes, :]
        fingerprint = hashlib.sha256(coordinates.tobytes()).digest()
        if fingerprint in seen:
            raise ValueError(f"duplicate receptor coordinates in {system} run {run}")
        seen.add(fingerprint)
        rows = tuple(run_rows(system, run, start, stop, distances(coordinates)))
        yield system, run, coordinates[:, :96, :], rows


def verified_runs(root, structures):
    """Yield each checked run with receptor Cα coordinates in Å and reporter rows."""
    archive = root / "md-trajectories.zip"
    pdb = structures / "7QCX.pdb"
    verify_digest(archive, ARCHIVE_SHA256)
    verify_digest(pdb, PDZ["7QCX"])
    import netCDF4

    reference, _, _ = topology(pdb)
    seen = set()
    with ZipFile(archive) as bundle, TemporaryDirectory() as scratch:
        top = Path(scratch) / "system.prmtop"
        nc = Path(scratch) / "trajectory.nc"
        for apo, bound in SYSTEMS.values():
            for system in (apo, bound):
                prefix = f"md-trajectories/trajectories/{system}/{system}"
                top.write_bytes(bundle.read(prefix + ".prmtop"))
                _, nodes, n_atoms = topology(
                    top, reference=reference, peptide=system == bound
                )
                with (
                    bundle.open(prefix + ".merged.prod.100-1000ns.nc") as src,
                    nc.open("wb") as dest,
                ):
                    shutil.copyfileobj(src, dest, length=1024**2)
                with netCDF4.Dataset(nc) as dataset:
                    yield from trajectory_runs(dataset, system, nodes, n_atoms, seen)


def measure(root, structures):
    return [row for _, _, _, rows in verified_runs(root, structures) for row in rows]
