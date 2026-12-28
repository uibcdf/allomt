"""Isolate four CARDS channels and optionally replay a saved peptide trajectory."""

import argparse
import hashlib
from dataclasses import replace
from itertools import product
from math import isclose
from pathlib import Path

import allomt

PENTALANINE = "aedcb9817e0a398b7a718104e13dd2d94e7819f0536ccea343cf6faa3dc69475"


def _angle(name, intervals, phase):
    # One flanking frame on each end puts both ends of every dwell in view.
    angles = [180 * phase]
    for steps in (*intervals, 1):
        phase ^= 1
        angles.extend([180 * phase] * steps)
    return allomt.CardsDihedral(name, angles, (0, 180), 90, "degree")


def controls():
    """Balance the two initial phases independently to isolate burst timing."""
    steady = (64, 64)
    burst = (64,) + (1,) * 64
    shifted = (1,) * 32 + (64,) + (1,) * 32
    phases = tuple(product((0, 1), repeat=2))
    results = {}
    for name, left, right, offsets in (
        ("offset bursts", burst, shifted, phases),
        ("synchronous bursts", burst, burst, phases),
        ("structure only", steady, steady, ((0, 0),)),
        ("structure vs disorder", steady, burst, ((0, 0), (0, 1))),
        ("disorder vs structure", burst, steady, ((0, 0), (1, 0))),
    ):
        segments = [
            allomt.CardsTrajectory(
                "binary controls",
                name,
                f"phase-{i}-{j}",
                tuple(range(130)),
                allomt.ThermodynamicQuantity(1, "ps"),
                (_angle("A", left, i), _angle("B", right, j)),
                "constructed timing control",
            )
            for i, j in offsets
        ]
        results[name] = allomt.analyze_cards(segments)
    return results


def peptide_segment(path):
    """Use MolSysMT for atom quartets, geometry, timing and source identity."""
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != PENTALANINE:
            raise ValueError("expected the pinned MolSysMT traj_pentalanine.h5")
    import molsysmt as msm
    from molsysmt import pyunitwizard as puw

    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    times = puw.get_value(msm.get(system, time=True), to_unit="ps")
    # A float32 time axis converted through fs can differ by one ULP.
    if len(times) != 5000 or any(
        not isclose(float(value), 10 * i, rel_tol=2e-7)
        for i, value in enumerate(times, start=1)
    ):
        raise ValueError("expected 5000 frames sampled every 10 ps")
    frames = tuple(range(len(times)))
    traces = []
    for kind, centers in (("phi", (-90, 90)), ("psi", (-10, 170))):
        atoms = msm.chemical_states.get_dihedral_quartets(system, **{kind: True})
        angles = msm.structure.get_dihedral_angles(
            system,
            dihedral_quartets=atoms,
            structure_indices=list(frames),
            use_gpu=False,
        )
        values = puw.get_value(angles, to_unit="degree")
        if values.shape != (5000, 5):
            raise ValueError("expected five angles of each kind")
        for column, quartet in enumerate(atoms):
            traces.append(
                allomt.CardsDihedral(
                    f"{kind}-{column + 1}",
                    values[:, column],
                    centers,
                    90,
                    "degree",
                    quartet,
                )
            )
    return allomt.CardsTrajectory(
        "capped pentalanine",
        "saved trajectory",
        path.name,
        frames,
        allomt.ThermodynamicQuantity(10, "ps"),
        traces,
        f"MolSysMT {msm.__version__} | {path.name} | sha256 {PENTALANINE} | first time 10 ps",
    )


def replay(path):
    segment = peptide_segment(path)
    for width in (90, 60):
        traces = tuple(replace(d, core_width=width) for d in segment.dihedrals)
        yield width, allomt.analyze_cards([replace(segment, dihedrals=traces)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pentalanine", type=Path, help="MolSysMT traj_pentalanine.h5")
    parser.add_argument(
        "--bibtex", action="store_true", help="Export CARDS method credits"
    )
    args = parser.parse_args()
    if args.bibtex:
        import ackredit

        with ackredit.session("CARDS"), allomt.attribution():
            results = list(controls().values())
            if args.pentalanine:
                results.extend(result for _, result in replay(args.pentalanine))
            if any(r.attribution["status"] != "recorded" for r in results):
                parser.error("Incomplete recording. Check the result attribution.")
            print(ackredit.get_attribution().report("bibtex"))
        return
    print("Control                   SS   SD   DS   DD   DM    H")
    for name, result in controls().items():
        pair = result.pairs[0]
        values = [term.normalized for term in (pair.ss, pair.sd, pair.ds, pair.dd)]
        print(
            f"{name:23}",
            *(f"{v:4.1f}" for v in (*values, pair.disorder_mediated, pair.holistic)),
        )
    if args.pentalanine:
        for width, result in replay(args.pentalanine):
            print(f"\nPentalanine, core width {width} degrees")
            print("Dihedral   Transitions   Classified frames   Disordered frames")
            for d in result.dynamics:
                a = d.assignments[0]
                print(
                    f"{d.name:10} {len(a.transition_frames):11} {len(a.disorder) - a.disorder.count(None):19} {a.disorder.count(1):19}"
                )
            print(
                "Pairs with common intervals",
                sum(p.holistic is not None for p in result.pairs),
                "of",
                len(result.pairs),
            )
            print(
                "Pairs with variation on both sides of each term",
                {
                    term: sum(
                        channel is not None and channel.both_vary
                        for channel in (getattr(pair, term) for pair in result.pairs)
                    )
                    for term in ("ss", "sd", "ds", "dd")
                },
            )


if __name__ == "__main__":
    main()
