"""Compare matched PDZ2 side-chain CARDS traces at two sampling intervals."""

import argparse
import json
from collections import Counter
from dataclasses import replace
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from _conformer_sources import verify_digest
from _pdz2_trajectory import ARCHIVE_SHA256, PDZ, RUNS, SYSTEMS, segments, topology
from replay_pdz2_sampling import credit_inputs

import allomt

LYSINE_ATOMS = ("N", "CA", "CB", "CG", "CD", "CE", "NZ")
TERMS = ("structural_all", "ss", "sd", "ds", "dd")


def residue_atoms(model, reference):
    import molsysmt as msm

    ids, names = msm.get(model, element="group", group_id=True, group_name=True)
    names = list(names)
    if names[:96] != reference or list(map(int, ids[:96])) != list(range(1, 97)):
        raise ValueError("unexpected PDZ2 domain correspondence")
    anchors = []
    for group in (37, 71):
        keys = {
            name: list(
                msm.select(model, f'group_index == {group} and atom_name == "{name}"')
            )
            for name in LYSINE_ATOMS
        }
        if names[group] != "LYS" or any(len(indices) != 1 for indices in keys.values()):
            raise ValueError("missing or ambiguous lysine chi1 mapping")
        anchors.append(tuple(int(indices[0]) for indices in keys.values()))
    return tuple(anchors)


def trajectories(archive, pdb, system, dihedrals):
    import molsysmt as msm
    import netCDF4
    import numpy as np
    from molsysmt import pyunitwizard as puw
    from molsysmt.native import Structures

    reference, _, _ = topology(pdb)
    prefix = f"md-trajectories/trajectories/{system}/{system}"
    with ZipFile(archive) as bundle, TemporaryDirectory(prefix="allomt-cards-") as work:
        top = Path(work) / "system.prmtop"
        top.write_bytes(bundle.read(prefix + ".prmtop"))
        model = msm.convert(top, to_form="molsysmt.MolSys")
        anchors = residue_atoms(model, reference)
        atoms = [atom for residue in anchors for atom in residue]
        quartets = tuple(
            tuple(
                range(
                    group * len(LYSINE_ATOMS) + n - 1, group * len(LYSINE_ATOMS) + n + 3
                )
            )
            for n in dihedrals
            for group in (0, 1)
        )
        names = tuple(f"Lys{residue} chi{n}" for n in dihedrals for residue in (38, 72))
        path = Path(work) / "coordinates.nc"
        with (
            bundle.open(prefix + ".merged.prod.100-1000ns.nc") as source,
            path.open("wb") as dest,
        ):
            copyfileobj(source, dest, length=1024**2)
        with netCDF4.Dataset(path) as dataset:
            time, coords = dataset["time"], dataset["coordinates"]
            times = time[:]
            if (
                time.dimensions != ("frame",)
                or coords.dimensions != ("frame", "atom", "spatial")
                or coords.units != "angstrom"
                or coords.shape != (len(times), msm.get(model, n_atoms=True), 3)
                or np.ma.is_masked(times)
                or not np.isfinite(times).all()
            ):
                raise ValueError("invalid coordinate identity, dimensions or time")
            for run, (start, stop) in zip(
                RUNS, segments(times.tolist(), time.units), strict=True
            ):
                positions = coords[start:stop, atoms, :]
                if np.ma.is_masked(positions) or not np.isfinite(positions).all():
                    raise ValueError("invalid chi1 atom coordinates")
                source = Structures(
                    coordinates=puw.quantity(np.asarray(positions), "angstrom")
                )
                angles = msm.structure.get_dihedral_angles(
                    source,
                    dihedral_quartets=quartets,
                    pbc=False,
                    use_gpu=False,
                )
                values = puw.get_value(angles, to_unit="degree")
                yield allomt.CardsTrajectory(
                    "human PTP1E PDZ2",
                    system,
                    f"{system}:{run:02}",
                    tuple(range(start, stop)),
                    allomt.ThermodynamicQuantity(500, "ps"),
                    tuple(
                        allomt.CardsDihedral(
                            name,
                            values[:, i],
                            (-60, 60, 180),
                            60,
                            "degree",
                            tuple(atoms[j] for j in quartet),
                        )
                        for i, (name, quartet) in enumerate(
                            zip(names, quartets, strict=True)
                        )
                    ),
                    f"Dryad 3r2280gf2 | {system} | MolSysMT {msm.__version__}",
                )


def resample(trace, stride):
    return replace(
        trace,
        frame_indices=trace.frame_indices[::stride],
        frame_interval=allomt.ThermodynamicQuantity(500 * stride, "ps"),
        dihedrals=tuple(replace(d, angles=d.angles[::stride]) for d in trace.dihedrals),
    )


def describe(runs):
    result = allomt.analyze_cards(runs)
    channels = {}
    for term in TERMS:
        score = getattr(result.pairs[0], term)
        channels[term] = (
            None
            if score is None
            else {
                "frames": score.frames,
                "normalized": score.normalized,
                "regime_counts": score.observed_states,
            }
        )
    shared = (Counter(), Counter())
    for a, b in zip(*(d.assignments for d in result.dynamics), strict=True):
        for first, second in zip(a.disorder, b.disorder, strict=True):
            if first is not None and second is not None:
                shared[0][first] += 1
                shared[1][second] += 1
    return {
        "scores": channels,
        "common_regime_frames": [
            [counts[label] for label in (0, 1)] for counts in shared
        ],
        "dynamics": [
            {
                "reporter": row.name,
                "separable": row.separable,
                "transitions": [len(a.transition_frames) for a in row.assignments],
                "regimes": [
                    [a.disorder.count(label) for label in (0, 1, None)]
                    for a in row.assignments
                ],
            }
            for row in result.dynamics
        ],
        "recorded": result.attribution["status"] == "recorded",
    }


def distal_screen(inputs):
    """Qualify a distal chi pair using odd runs and evaluate only that pair."""
    eligible, selected = {}, None
    for number in (2, 3, 4):
        offset = 2 * (number - 2)
        traces = {
            system: tuple(
                replace(r, dihedrals=r.dihedrals[offset : offset + 2]) for r in rows
            )
            for system, rows in inputs.items()
        }
        support = {
            system: describe(rows[::2])["common_regime_frames"]
            for system, rows in traces.items()
        }
        passes = all(min(pair) >= 25 for counts in support.values() for pair in counts)
        eligible[number] = {"support": support, "eligible": passes}
        if selected is None and passes:
            selected = number, traces
    return {
        "odd_run_screen": eligible,
        "selected_chi": None if selected is None else selected[0],
        "even_run_evaluation": None
        if selected is None
        else {
            system: {
                stride: describe(tuple(resample(row, stride) for row in rows[1::2]))
                for stride in (1, 2)
            }
            for system, rows in selected[1].items()
        },
    }


def run(archive, pdb, systems, *, screen=False):
    verify_digest(archive, ARCHIVE_SHA256)
    verify_digest(pdb, PDZ["7QCX"])
    if screen:
        if len(systems) != 4:
            raise ValueError("qualify the same pair across both starting families")
        return distal_screen(
            {
                system: tuple(trajectories(archive, pdb, system, (2, 3, 4)))
                for system in systems
            }
        )
    result = {}
    for system in systems:
        traces = tuple(trajectories(archive, pdb, system, (1,)))
        result[system] = {
            stride: {
                "all": describe(
                    runs := tuple(resample(trace, stride) for trace in traces)
                ),
                "by_run": {row.segment_id: describe([row]) for row in runs},
                "odd": describe(runs[::2]),
                "even": describe(runs[1::2]),
            }
            for stride in (1, 2)
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("pdb", type=Path)
    parser.add_argument(
        "--system", choices=tuple(s for pair in SYSTEMS.values() for s in pair)
    )
    parser.add_argument("--screen-distal", action="store_true")
    parser.add_argument("--bibtex", type=Path)
    options = parser.parse_args()
    systems = (
        (options.system,)
        if options.system
        else tuple(s for p in SYSTEMS.values() for s in p)
    )
    if options.bibtex:
        import ackredit

        with ackredit.session("PDZ2 CARDS"), allomt.attribution():
            report = run(
                options.archive, options.pdb, systems, screen=options.screen_distal
            )
            if not options.screen_distal and any(
                not row["all"]["recorded"]
                for x in report.values()
                for row in x.values()
            ):
                raise RuntimeError("missing CARDS analysis credit")
            credit_inputs(ackredit, cards=True)
            options.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    else:
        report = run(
            options.archive, options.pdb, systems, screen=options.screen_distal
        )
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
