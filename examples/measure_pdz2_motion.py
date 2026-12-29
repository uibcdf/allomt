"""Measure PDZ2 motion and snapshot responses. See devguide/pdz2_motion.md."""

import argparse
import csv
import sys
from itertools import product
from pathlib import Path

import elastnetmt as enm
import molsysmt as msm
import numpy as np
import pyunitwizard as puw
from _pdz2_trajectory import ARCHIVE_SHA256, RUNS, SYSTEMS, verified_runs
from molsysmt.native import Structures
from replay_conformer_stiffness import CUTOFFS, check_scan
from replay_pdz2_sampling import credit_inputs
from scan_violin_stiffness import network

import allomt

CPU = dict(parallel=False, num_threads=1, use_gpu=False)
NODES = tuple(range(96))
REPORTER = (37, 71)
OFFSETS = (449, 1349)
LABELS = tuple(label for pair in SYSTEMS.values() for label in pair)
REFERENCE = allomt.ReceptorContext(
    f"PDZ2 C-alpha projection sha256 {ARCHIVE_SHA256}", "residues 1-96", NODES
)


def structures(xyz):
    return Structures(
        coordinates=puw.quantity(np.asarray(xyz, dtype=float), "angstrom")
    )


def relative_covariance(fitted, selection="all", indices="all"):
    """Sum the three same-axis blocks of the complete MolSysMT PCA."""
    vectors, spectrum = msm.structure.principal_component_analysis(
        fitted, selection=selection, structure_indices=indices, **CPU
    )
    w = puw.get_value(spectrum, to_unit="angstrom**2")
    if not np.isfinite(w).all() or w.sum() <= 0:
        raise ValueError("no usable coordinate variance")
    modes = vectors.reshape(len(w), 3, -1)
    # The provider returns eigenvectors in rows, coordinates in x,y,z blocks.
    return np.einsum("kdi,kdj,k->ij", modes, modes, w / w.sum(), optimize=True)


def pair_counts(frames):
    distances = msm.structure.get_distances(frames, pbc=False, **CPU)
    d = puw.get_value(distances, to_unit="angstrom")
    if d.shape != (1800, len(NODES), len(NODES)) or not np.isfinite(d).all():
        raise ValueError("incomplete contact observations")
    result = {}
    for cutoff in CUTOFFS:
        limit = puw.get_value(puw.quantity(cutoff), to_unit="angstrom")
        counts = np.count_nonzero(d <= limit, axis=0)
        result[cutoff] = {
            (int(i), int(j)): int(counts[i, j])
            for i, j in zip(*np.nonzero(np.triu(counts, 1)), strict=True)
        }
    return result


def pair_correlation(fitted, indices, label, contacts):
    relative = relative_covariance(fitted, list(REPORTER), indices)
    run = allomt.MotionRun(
        label, len(indices), REPORTER, relative, {REPORTER: contacts}
    )
    motion = allomt.build_motion_network(
        [run], reference=REFERENCE, min_contact_fraction=0.75, provenance=label
    )
    return motion.model.correlations[0][1]


def sample(xyz, reference, label):
    frames = structures(xyz)
    counts = pair_counts(frames)

    def fit(selection):
        return msm.structure.least_rmsd_fit(
            frames,
            selection_fit=selection,
            reference_molecular_system=reference,
            reference_selection_fit=selection,
            **CPU,
        )

    aligned = fit("all")
    relative = relative_covariance(aligned)
    alternate = fit([i for i in NODES if i not in (*REPORTER, 8)])
    # Measure the same pair under all fits. Contacts are rotation invariant.
    distances = msm.structure.get_distances(
        frames, selection=[37], selection_2=[71], pbc=False, **CPU
    )
    contact = puw.get_value(distances, to_unit="angstrom")[:, 0, 0] <= 7
    checks = {}
    for key, coords, start, end in (
        ("first", aligned, 0, 900),
        ("second", aligned, 900, 1800),
        ("omit_fit", alternate, 0, 1800),
    ):
        checks[key] = pair_correlation(
            coords,
            list(range(start, end)),
            label + " " + key,
            int(contact[start:end].sum()),
        )
    return counts, relative, checks


def scan_geometry(template, snapshots, recording):
    template.structures = structures(np.stack(list(snapshots.values())))
    panels = [
        network(template, NODES, cutoff, index=index, sample=label)
        for index, label in enumerate(snapshots)
        for cutoff in CUTOFFS
    ]
    scan = allomt.scan_stiffness_reporters(
        panels, reference=REFERENCE, groups=[8], pairs=[REPORTER], factors=(0.5, 2.0)
    )
    check_scan(scan, len(NODES), recording)
    springs = {
        (e.replicate, e.setting, e.label): len(e.modified_contacts)
        for e in scan.evaluations
    }
    for effect in scan.effects:
        for obs in effect.correlations:
            system, run, frame = obs.replicate.split()
            yield {
                "system": system,
                "run": run,
                "offset": frame,
                "cutoff": obs.setting,
                "factor": effect.factor,
                "springs": springs[obs.replicate, obs.setting, effect.label],
                "outside_panel": int(set(REPORTER) <= set(effect.outside_atoms)),
                "contact": int(obs.contact),
                "gnm": f"{obs.before:.9f}",
                "perturbed": f"{obs.after:.9f}",
                "difference": f"{obs.difference:.9f}",
            }


def measure(root, pdb, recording=False):
    samples = {key: [] for key in product(CUTOFFS, LABELS)}
    snapshots, controls = {}, {}
    template = None
    for system, run, xyz, _ in verified_runs(root, pdb):
        if template is None:
            src = msm.convert(str(pdb / "7QCX.pdb"), to_form="molsysmt.MolSys")
            template = msm.extract(
                src, selection='atom_name=="CA"', structure_indices=[0]
            )
            if msm.get(template, element="atom", group_index=True) != list(NODES):
                raise ValueError("unexpected fit reference")
        label = f"{system} {run}"
        counts, relative, controls[label] = sample(xyz, template, label)
        for cutoff in CUTOFFS:
            samples[cutoff, system].append(
                allomt.MotionRun(label, len(xyz), NODES, relative, counts[cutoff])
            )
        for index in OFFSETS:
            snapshots[f"{label} {index}"] = xyz[index].copy()
        if run == 10:
            print(f"Measured {system}", file=sys.stderr, flush=True)
    networks = {}
    for key, observations in samples.items():
        cutoff, system = key
        if [r.label for r in observations] != [f"{system} {i}" for i in RUNS]:
            raise ValueError("incomplete PDZ2 runs")
        networks[key] = allomt.build_motion_network(
            observations,
            reference=REFERENCE,
            min_contact_fraction=0.75,
            provenance=f"{system}, C-alpha, 7QCX fit, {cutoff}, equal mean over 10 runs",
        )
        if recording and networks[key].attribution["status"] != "recorded":
            raise RuntimeError("missing trajectory attribution")
    rows = []
    for system, run in product(LABELS, RUNS):
        label = f"{system} {run}"
        result = networks[CUTOFFS[0], system]
        values = {"full": result.run_correlations[label][37][71], **controls[label]}
        rows.append(
            {"system": system, "run": run, **{k: f"{v:.9f}" for k, v in values.items()}}
        )

    edges = []
    for cutoff in CUTOFFS:
        common = set.intersection(
            *(set(networks[cutoff, label].model.contacts) for label in LABELS)
        )
        for a, b in sorted(common):
            edges.append(
                {
                    "cutoff": cutoff,
                    "i": a + 1,
                    "j": b + 1,
                    "min_occupancy": min(
                        networks[cutoff, s].contact_fractions[a, b] for s in LABELS
                    ),
                    **{s: networks[cutoff, s].model.correlations[a][b] for s in LABELS},
                }
            )
    print("Scanning 80 snapshots", file=sys.stderr, flush=True)
    return {
        "motion": rows,
        "edges": edges,
        "stiffness": list(scan_geometry(template, snapshots, recording)),
    }


def credit(ackredit):
    credit_inputs(ackredit, motion=True)
    with ackredit.scope("pdz2_motion.measure"):
        for doi, title, author, journal, year, volume, pages, criterion in (
            (
                "10.1364/JOSAA.4.000629",
                "Closed-form solution of absolute orientation using unit quaternions",
                "Horn, Berthold K. P.",
                "Journal of the Optical Society of America A",
                1987,
                "4",
                "629--642",
                "unit quaternion for the optimal rotation in MolSysMT's CPU fit",
            ),
            (
                "10.1107/S0108767388010128",
                "On the orthogonal transformation used for structural comparisons",
                "Kearsley, S. K.",
                "Acta Crystallographica Section A",
                1989,
                "45",
                "208--210",
                "quaternion eigenproblem for structural superposition",
            ),
            (
                "10.1080/14786440109462720",
                "LIII. On lines and planes of closest fit to systems of points in space",
                "Pearson, Karl",
                "Philosophical Magazine",
                1901,
                "2",
                "559--572",
                "principal axes of positional variation",
            ),
        ):
            key = "doi:" + doi.lower()
            ackredit.register_item(
                id=key,
                type="article",
                doi=doi,
                title=title,
                authors=[author],
                journal=journal,
                year=year,
                volume=volume,
                pages=pages,
            )
            ackredit.track_item(
                key, roles=["scientific_criterion"], context={"criterion": criterion}
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="directory with md-trajectories.zip")
    parser.add_argument("structures", type=Path, help="directory with 7QCX.pdb")
    parser.add_argument(
        "output", type=Path, help="new directory for the three CSV files"
    )
    parser.add_argument(
        "--bibtex", action="store_true", help="record the measurement bibliography"
    )
    args = parser.parse_args()
    args.output.mkdir()
    if args.bibtex:
        import ackredit

        with ackredit.session("PDZ2 motions"), allomt.attribution(), enm.attribution():
            result = measure(args.root, args.structures, recording=True)
            credit(ackredit)
            bib = ackredit.get_attribution().report("bibtex")
        (args.output / "measure.bib").write_text(bib, encoding="utf-8")
    else:
        result = measure(args.root, args.structures)
    for name, rows in result.items():
        with (args.output / f"{name}.csv").open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
