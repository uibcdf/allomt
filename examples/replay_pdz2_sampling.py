"""Measure PDZ2 run blocks or compare the two conditions from a saved CSV."""

import argparse
import csv
import math
import sys
from itertools import product
from pathlib import Path
from statistics import fmean

from _conformer_sources import credit_software, pdz2_sources
from _pdz2_trajectory import (
    ARCHIVE_SHA256,
    BLOCKS,
    CLOCK_PS,
    REPORTERS,
    RUNS,
    SYSTEMS,
    check_spans,
    measure,
)


def read_blocks(rows):
    blocks = {}
    for row in rows:
        run = int(row["run"])
        key = row["system"], row["reporter"], run
        if key in blocks:
            raise ValueError(f"duplicate run observation {key}")
        span = tuple(
            int(row[k]) for k in ("first_frame", "last_frame", "first_ps", "last_ps")
        )
        if span != (
            (run - 1) * len(CLOCK_PS),
            run * len(CLOCK_PS) - 1,
            CLOCK_PS[0],
            CLOCK_PS[-1],
        ):
            raise ValueError(f"incorrect run limits {key}")
        check_spans(
            row["system"],
            run,
            float(row["min_step_angstrom"]),
            float(row["max_step_angstrom"]),
            float(row["max_reach_angstrom"]),
        )
        values = [float(row[k]) for k in BLOCKS]
        lo, hi = float(row["min_angstrom"]), float(row["max_angstrom"])
        if not (0 <= lo <= min(values) <= max(values) <= hi < math.inf) or not all(
            map(math.isfinite, values)
        ):
            raise ValueError(f"invalid block distances {key}")
        blocks[key] = values

    systems = [system for pair in SYSTEMS.values() for system in pair]
    if blocks.keys() != set(product(systems, REPORTERS, RUNS)):
        raise ValueError("expected both reporters in all 40 PDZ2 runs")
    return blocks


def summarize(rows):
    """Use equal run weights. Independently omit one run in each arm."""
    blocks = read_blocks(rows)
    for family, (free, peptide) in SYSTEMS.items():
        for reporter in REPORTERS:
            a, b = ([blocks[arm, reporter, i] for i in RUNS] for arm in (free, peptide))
            free_means = list(map(fmean, a))
            peptide_means = list(map(fmean, b))

            def contrast(window):
                return fmean(fmean(run[window]) for run in b) - fmean(
                    fmean(run[window]) for run in a
                )

            omitted = [
                fmean(peptide_means[:j] + peptide_means[j + 1 :])
                - fmean(free_means[:i] + free_means[i + 1 :])
                for i, j in product(range(len(RUNS)), repeat=2)
            ]
            yield {
                "start": family,
                "reporter": reporter,
                "free_angstrom": f"{fmean(free_means):.6f}",
                "peptide_angstrom": f"{fmean(peptide_means):.6f}",
                "delta_angstrom": f"{contrast(slice(None)):.6f}",
                "first_half_angstrom": f"{contrast(slice(3)):.6f}",
                "second_half_angstrom": f"{contrast(slice(3, None)):.6f}",
                "omit_min_angstrom": f"{min(omitted):.6f}",
                "omit_max_angstrom": f"{max(omitted):.6f}",
                "omit_positive": sum(x > 0 for x in omitted),
                "omit_negative": sum(x < 0 for x in omitted),
            }


def credit_inputs(ackredit, *, motion=False, cards=False):
    import molsysmt
    import netCDF4
    import numpy
    import openmm
    import pyunitwizard

    dataset = {
        "id": "doi:10.5061/dryad.3r2280gf2",
        "doi": "10.5061/dryad.3r2280gf2",
        "authors": ["Schneider, Markus"],
        "year": 2022,
        "type": "dataset",
        "title": "Molecular Dynamics trajectories of the human PDZ2 domain",
    }
    uses = {
        dataset["doi"]: f"AMBER inputs, archive sha256 {ARCHIVE_SHA256}",
        "10.2210/pdb7QCX/pdb": "receptor sequence and residue numbering",
        "10.1038/s41467-022-33687-x": "choice of Lys38 and Lys72",
        "10.1371/journal.pone.0265194": "starting structures and simulation protocol",
    }
    if motion:
        uses["10.2210/pdb7QCX/pdb"] = "sequence, residue map and fit to model 1"
        uses["10.1371/journal.pone.0265194"] += ", location of Val9"
    stage = "pdz2_cards" if cards else "pdz2_motion" if motion else "pdz2_sampling"
    with ackredit.scope(f"{stage}.measure"):
        for item in (dataset, *pdz2_sources("7QCX")):
            ackredit.register_item(**item)
            ackredit.track_item(
                item["id"], roles=["data_source"], context={"use": uses[item["doi"]]}
            )
        for title, module, use in (
            (
                "MolSysMT",
                molsysmt,
                "atom selection, distances, least-RMSD fit and PCA"
                if motion
                else "atom selection and side-chain dihedrals"
                if cards
                else "atom selection and pair distances",
            ),
            ("OpenMM", openmm, "AMBER topology reader used by MolSysMT"),
            ("netCDF4", netCDF4, "time and coordinate reader"),
            (
                "PyUnitWizard",
                pyunitwizard,
                "angle and coordinate units" if cards else "angstrom conversion",
            ),
            (
                "NumPy",
                numpy,
                "frame checks, covariance traces and contacts"
                if motion
                else "frame checks and block means",
            ),
        ):
            credit_software(ackredit, title, module.__version__, use)


def replay(root, structures, *, bibtex=None):
    if bibtex is None:
        return measure(root, structures)

    import ackredit

    with ackredit.session("PDZ2 trajectory sampling"):
        rows = measure(root, structures)
        credit_inputs(ackredit)
        attribution = ackredit.get_attribution()
        bibliography = attribution.report("bibtex")
    with bibtex.open("x", encoding="utf-8") as stream:
        stream.write(bibliography)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    run = commands.add_parser("measure", help="verify and measure all four AMBER pairs")
    run.add_argument("root", type=Path, help="directory with md-trajectories.zip")
    run.add_argument("structures", type=Path, help="directory with 7QCX.pdb")
    run.add_argument("--bibtex", type=Path, help="save credits to a new file")
    compare = commands.add_parser(
        "summarize", help="contrast conditions without MD dependencies"
    )
    compare.add_argument("table", type=Path, help="CSV from measure")
    args = parser.parse_args()
    if args.action == "measure":
        result = replay(args.root, args.structures, bibtex=args.bibtex)
    else:
        with args.table.open(newline="") as stream:
            result = list(summarize(csv.DictReader(stream)))
    writer = csv.DictWriter(sys.stdout, fieldnames=result[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)


if __name__ == "__main__":
    main()
