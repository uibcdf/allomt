"""Prepare two PDZ2 motion samples and matched Val9 controls for #72."""

import argparse
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path

import elastnetmt as enm
import molsysmt as msm
import numpy as np
import pyunitwizard as puw
from _pdz2_holdout import (
    CUTOFFS,
    FACTORS,
    MIN_OCCUPANCY,
    NODES,
    OFFSETS,
    REPORTER,
    SUBSETS,
    SYSTEM_LABELS,
    TARGET,
    match_controls,
    subset,
    write_tables,
)
from _pdz2_trajectory import RUNS, verified_runs
from measure_pdz2_motion import CPU, REFERENCE, credit, sample, structures
from replay_conformer_stiffness import check_scan
from scan_violin_stiffness import network

import allomt


def collect(root, pdb):
    """Keep individual run observations until after the split."""
    template = None
    samples = defaultdict(list)
    snapshots = {}
    for system, run, xyz, _ in verified_runs(root, pdb):
        if template is None:
            src = msm.convert(str(pdb / "7QCX.pdb"), to_form="molsysmt.MolSys")
            template = msm.extract(
                src, selection='atom_name=="CA"', structure_indices=[0]
            )
            if msm.get(template, element="atom", group_index=True) != list(NODES):
                raise ValueError("unexpected fit reference")
        label = f"{system} {run}"
        counts, relative, _ = sample(xyz, template, label)
        for cutoff in CUTOFFS:
            samples[cutoff, system, subset(run)].append(
                allomt.MotionRun(label, len(xyz), NODES, relative, counts[cutoff])
            )
        for offset in OFFSETS:
            snapshots[system, run, offset] = xyz[offset].copy()
        if run == RUNS[-1]:
            print("Measured", system, file=sys.stderr, flush=True)
    return samples, template, snapshots


def edges(samples, recording=False):
    """Include any eligible edge and store all eight weights for that pair."""
    rows = []
    for cutoff in CUTOFFS:
        graphs = {}
        for part, system in product(SUBSETS, SYSTEM_LABELS):
            runs = samples[cutoff, system, part]
            expected = [f"{system} {i}" for i in RUNS if subset(i) == part]
            if [r.label for r in runs] != expected:
                raise ValueError("incomplete or overlapping run assignment")
            graph = allomt.build_motion_network(
                runs,
                reference=REFERENCE,
                min_contact_fraction=MIN_OCCUPANCY,
                provenance=f"{cutoff}, 7QCX fit, equal mean of {expected}",
            )
            if recording and graph.attribution["status"] != "recorded":
                raise RuntimeError("missing motion credit")
            graphs[f"{part}_{system}"] = graph
        pairs = set().union(*(g.model.contacts for g in graphs.values()))
        for i, j in sorted(pairs):
            row = {"cutoff": cutoff, "i": i + 1, "j": j + 1}
            for key, graph in graphs.items():
                row[f"occupancy_{key}"] = graph.contact_fractions.get((i, j), 0.0)
                row[f"weight_{key}"] = graph.model.correlations[i][j]
            rows.append(row)
    return rows


def descriptors(distances):
    """Reporter distances in Å and degrees at each cutoff on the same geometry."""
    if distances.shape != (len(NODES), len(NODES)) or not np.isfinite(distances).all():
        raise ValueError("incomplete distance map")
    limits = [puw.get_value(puw.quantity(c), to_unit="angstrom") for c in CUTOFFS]
    degrees = [np.count_nonzero(distances <= radius, axis=1) - 1 for radius in limits]
    return {
        i: (
            float(distances[i, REPORTER[0]]),
            float(distances[i, REPORTER[1]]),
            int(degrees[0][i]),
            int(degrees[1][i]),
        )
        for i in NODES
    }


def matched_response(template, index, key, features, recording=False):
    system, run, offset = key
    label = f"{system} {run} {offset}"
    identifiers = dict(system=system, run=run, offset=offset)
    candidates = match_controls(features)
    chosen = candidates[0] if candidates else None
    sites = []
    for i in (TARGET, *candidates):
        a, b, n7, n8 = features[i]
        sites.append(
            dict(
                **identifiers,
                residue=i + 1,
                unit="angstrom",
                d38=a,
                d72=b,
                degree7=n7,
                degree8=n8,
            )
        )
    panels = [network(template, NODES, c, index=index, sample=label) for c in CUTOFFS]
    scan = allomt.scan_stiffness_reporters(
        panels,
        reference=REFERENCE,
        groups=[TARGET] if chosen is None else [TARGET, chosen],
        pairs=[REPORTER],
        factors=FACTORS,
    )
    check_scan(scan, len(NODES), recording)
    springs = {(e.setting, e.label): len(e.modified_contacts) for e in scan.evaluations}
    changes = {}
    for effect in scan.effects:
        if not set(REPORTER) <= set(effect.outside_atoms):
            raise ValueError("intervention reaches reporter")
        for obs in effect.correlations:
            k = CUTOFFS.index(obs.setting)
            if (
                obs.contact
                or springs[obs.setting, effect.label] != features[effect.atom][k + 2]
            ):
                raise ValueError("unexpected GNM contacts")
            changes[effect.atom, obs.setting, effect.factor] = obs.difference
    rows = []
    for cutoff, factor in product(CUTOFFS, FACTORS):
        rows.append(
            dict(
                **identifiers,
                cutoff=cutoff,
                factor=factor,
                val9=f"{changes[TARGET, cutoff, factor]:.9f}",
                control="" if chosen is None else chosen + 1,
                response=""
                if chosen is None
                else f"{changes[chosen, cutoff, factor]:.9f}",
            )
        )
    return sites, rows


def measure(root, pdb, recording=False):
    samples, template, snapshots = collect(root, pdb)
    weights = edges(samples, recording)
    template.structures = structures(np.stack(list(snapshots.values())))
    ds = msm.structure.get_distances(template, pbc=False, **CPU)
    distances = puw.get_value(ds, to_unit="angstrom")
    controls, responses = [], []
    for i, key in enumerate(snapshots):
        sites, rows = matched_response(
            template, i, key, descriptors(distances[i]), recording
        )
        controls.extend(sites)
        responses.extend(rows)
        if (i + 1) % 20 == 0:
            print("Scanned", i + 1, "snapshots", file=sys.stderr, flush=True)
    return dict(edges=weights, controls=controls, responses=responses)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "root", type=Path, help="directory containing md-trajectories.zip"
    )
    parser.add_argument("structures", type=Path, help="directory containing 7QCX.pdb")
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    args.output.mkdir()
    if args.bibtex:
        import ackredit

        with (
            ackredit.session("PDZ2 split and controls"),
            allomt.attribution(),
            enm.attribution(),
        ):
            result = measure(args.root, args.structures, True)
            credit(ackredit)
            bib = ackredit.get_attribution().report("bibtex")
        (args.output / "measure.bib").write_text(bib, encoding="utf-8")
    else:
        result = measure(args.root, args.structures)
    write_tables(args.output, result)


if __name__ == "__main__":
    main()
