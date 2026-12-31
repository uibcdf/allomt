"""Compare fixed structural routes with independently acquired PDZ2 amide shifts."""

import argparse
import json
from collections import Counter
from dataclasses import replace
from math import hypot, isfinite
from pathlib import Path
from statistics import fmean

from _conformer_sources import credit_software, pdb_source, verify_digest

import allomt

STRUCTURES = {
    "3LNX": "c84143832dd950a7955f0610b98bf7d5af868b3ff8172d4064c7b9eb9bbfa394",
    "3LNY": "ea065f8dd9a70d69033fb06e5f7a5978c1db53c4ea9d46e646d9470ebfc608b5",
}
SHIFTS = {
    "34688": "447cf5af24341c99724393c78e887c52bdfe72b0d0356b4cc6ce08841c5e5e76",
    "34689": "6d1390dbde33bd33b699238fe0f32646966dfaec5f581d47c225f602638eb0d5",
}
METHODS = ("weighted_current", "unit_current", "paths", "mask", "degree", "proximity")
MODES = 32
TOP = 10


def nodes(system):
    from evaluate_design_panel import _atom_labels

    fields, keys = _atom_labels(system)
    atoms = {
        (int(pos), name): i
        for i, (chain, pos, name) in enumerate(keys)
        if chain == "A" and pos.isdecimal() and fields["atom_name"][i] == "CA"
    }
    if not atoms or len(atoms) != len({position for position, _ in atoms}):
        raise ValueError("PDZ2 alpha carbons do not resolve uniquely")
    return fields, keys, atoms


def axes(directory):
    import molsysmt as msm
    from molsysmt import pyunitwizard as puw

    apo, bound = (directory / f"{code}.pdb" for code in STRUCTURES)
    for p in (apo, bound):
        verify_digest(p, STRUCTURES[p.stem])
    receptor, holo = (
        msm.convert(p, to_form="molsysmt.MolSys", structure_indices=0)
        for p in (apo, bound)
    )
    groups, _, apo_nodes = nodes(receptor)
    fields, keys, holo_nodes = nodes(holo)
    peptide = [
        i
        for i, key in enumerate(keys)
        if key[0] == "B"
        and fields["group_type"][i] == "amino acid"
        and fields["atom_type"][i] not in {"H", "D"}
    ]
    terminal = [i for i in peptide if keys[i] == ("B", "8", "VAL")]
    if not terminal:
        raise ValueError("no mapped peptide C-terminal valine")
    distances = msm.structure.get_distances(
        holo,
        selection=list(holo_nodes.values()),
        selection_2=terminal,
        structure_indices=0,
        pbc=False,
    )
    ranks = puw.get_value(distances, to_unit="angstrom")[0].min(axis=1)
    anchor = min(zip(ranks, holo_nodes, strict=True))[1]
    alpha = next(
        (int(line[21:25]), int(line[33:37]))
        for line in apo.read_text().splitlines()
        if line.startswith("HELIX ") and line[19] == "A" and int(line[38:40]) == 1
    )
    center = fmean(alpha)
    remote = min(
        (key for key in apo_nodes if alpha[0] <= key[0] <= alpha[1]),
        key=lambda key: (abs(key[0] - center), key[0]),
    )
    (contacts,) = msm.structure.get_contacts(
        holo,
        selection=peptide,
        selection_2='chain_id == "A" and group_type == "amino acid" and atom_type != "H"',
        structure_indices=0,
        threshold="5 angstrom",
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    touching = {int(keys[i][1]) for _, i in contacts}
    return receptor, groups["group_index"], apo_nodes, (anchor, remote), touching


def predict(directory):
    import elastnetmt as enm
    import molsysmt as msm
    import networkx as nx
    import numpy as np
    from molsysmt import pyunitwizard as puw

    system, groups, atom_by_key, (anchor, remote), touching = axes(directory)
    atoms = tuple(atom_by_key.values())
    source, target = (atom_by_key[key] for key in (anchor, remote))
    ref = allomt.ReceptorContext(
        f"3LNX sha256 {STRUCTURES['3LNX']}", "PDZ2 chain A", groups
    )
    network = enm.GaussianNetworkModel(
        system,
        selection=f"atom_index in {list(atoms)}",
        cutoff="8 angstrom",
        pbc=False,
        engine="vectorized",
    )
    if tuple(network.atom_indices) != atoms:
        raise ValueError("GNM node axis mismatch")
    correlations = network.get_cross_correlations(n_modes=MODES)
    (pairs,) = msm.structure.get_contacts(
        system,
        selection=atoms,
        structure_indices=0,
        threshold="8 angstrom",
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    model = allomt.CommunicationModel(
        ref,
        atoms,
        tuple(map(tuple, pairs)),
        correlations,
        "ElastNetMT GNM 32 modes, 8 Å contacts",
    )
    settings = dict(
        reference=ref,
        source_atom=source,
        target_atom=target,
        graph_backend=nx,
        array_backend=np,
    )
    weighted = allomt.assess_communication_flow(model, **settings)
    unit = allomt.assess_communication_flow(
        replace(
            model,
            contacts=tuple(weighted.edge_currents),
            correlations=np.ones_like(correlations),
            provenance="unit weights on the same eligible contacts",
        ),
        **settings,
    )
    routes = allomt.compare_communication_routes(
        {"PDZ2": model},
        reference=ref,
        site_id="RA-GEF2 terminal Val",
        site_atoms=(source,),
        functional_atoms=(target,),
        graph_backend=nx,
        max_paths=5,
    )
    if not weighted.connected or len(routes.routes) != 5:
        raise ValueError("model lacks the expected connected route alternatives")
    participation = Counter(atom for row in routes.routes for atom in row.atoms[1:-1])
    masks = {}
    for intervention in routes.perturbations:
        (outcome,) = intervention.outcomes
        damage = outcome.after_cost
        masks[intervention.atom] = (
            None if damage is None else round(damage - outcome.before_cost, 12)
        )
    degree = Counter(atom for edge in weighted.edge_currents for atom in edge)
    separation = msm.structure.get_distances(
        system,
        selection=atoms,
        selection_2=[source, target],
        structure_indices=0,
        pbc=False,
    )
    proximity = dict(
        zip(
            atoms,
            puw.get_value(separation, to_unit="angstrom")[0].sum(axis=1),
            strict=True,
        )
    )
    by_atom = {atom: key[0] for key, atom in atom_by_key.items()}
    return {
        "endpoints": (anchor, remote),
        "excluded_peptide_contacts": sorted(touching),
        "paths": [[by_atom[a] for a in row.atoms] for row in routes.routes],
        "scores": {
            position: {
                "residue": name,
                "weighted_current": weighted.intermediate_currents[atom],
                "unit_current": unit.intermediate_currents[atom],
                "paths": participation[atom],
                "mask": masks.get(atom, 0.0),
                "degree": degree[atom],
                "proximity": -float(proximity[atom]),
            }
            for (position, name), atom in atom_by_key.items()
            if atom in weighted.intermediate_currents
            and atom not in {source, target}
            and position not in touching
        },
        "runtime": {
            "molsysmt": msm.__version__,
            "elastnetmt": enm.__version__,
            "networkx": nx.__version__,
        },
        "credit_recorded": [
            r.attribution["status"] == "recorded" for r in (weighted, unit, routes)
        ],
    }


def amide_shifts(directory, accession):
    import gemmi

    path = directory / f"bmr{accession}_3.str"
    verify_digest(path, SHIFTS[accession])
    lines = path.read_text().splitlines()
    (start,) = (
        i for i, line in enumerate(lines) if line.strip() == "_Atom_chem_shift.ID"
    )
    if lines[start - 1].strip() != "loop_":
        raise ValueError("expected a discrete chemical-shift loop")
    stop = next(i for i in range(start, len(lines)) if lines[i].strip() == "stop_")
    # The NMR-STAR saveframes also have loops outside Gemmi's mmCIF grammar.
    # The selected loop contains only scalar rows and can be read independently.
    block = gemmi.cif.read_string(
        "data_chemical_shifts\n" + "\n".join(lines[start - 1 : stop]) + "\n"
    ).sole_block()
    shifts = {}
    rows = block.find(
        "_Atom_chem_shift.", ["Entity_ID", "Comp_index_ID", "Comp_ID", "Atom_ID", "Val"]
    )
    for entity, number, name, atom, value in rows:
        if entity != "1" or atom not in {"H", "N"} or value in {".", "?"}:
            continue
        key = int(number), name, atom
        numeric = float(value)
        if key in shifts or not isfinite(numeric):
            raise ValueError(f"unresolved amide assignment: {accession}, {key}")
        shifts[key] = numeric
    if not shifts:
        raise ValueError("no amide chemical shifts were received")
    return shifts


def score(report, directory):
    apo, bound = (amide_shifts(directory, accession) for accession in SHIFTS)
    eligible = {}
    for site, row in report["scores"].items():
        position, name = int(site), row["residue"]
        h, n = (position, name, "H"), (position, name, "N")
        if h in apo and h in bound and n in apo and n in bound:
            eligible[position] = row, hypot(bound[h] - apo[h], (bound[n] - apo[n]) / 5)
    if len(eligible) <= TOP:
        raise ValueError(
            "too few matched amide measurements for the top-ten comparison"
        )
    methods = {}
    for name in METHODS:
        ranking = sorted(
            eligible,
            key=lambda i: (
                eligible[i][0][name] is not None,
                -(eligible[i][0][name] or 0),
                i,
            ),
        )
        selected = ranking[:TOP]
        methods[name] = {
            "leading_positions": selected,
            "mean_shift_ppm": fmean(eligible[i][1] for i in selected),
            "cutoff_tie": eligible[ranking[TOP - 1]][0][name]
            == eligible[ranking[TOP]][0][name],
        }
    return {"common_coverage": len(eligible), "methods": methods}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("structures", type=Path)
    parser.add_argument("--measurements", type=Path)
    parser.add_argument("--bibtex", type=Path)
    args = parser.parse_args()
    if args.bibtex:
        import ackredit
        import elastnetmt

        with (
            ackredit.session("PDZ2 routes and amide shifts"),
            allomt.attribution(),
            elastnetmt.attribution(),
        ):
            report = predict(args.structures)
            if not all(report["credit_recorded"]):
                raise RuntimeError("missing route or current-flow credit")
            credit_software(
                ackredit,
                "MolSysMT",
                report["runtime"]["molsysmt"],
                "PDZ2 atoms and distance measurements",
            )
            authors = [
                "Zhang, J.",
                "Sapienza, P. J.",
                "Ke, H.",
                "Chang, A.",
                "Hengel, S. R.",
                "Wang, H.",
                "Phillips, G. N.",
                "Lee, A. L.",
            ]
            for code, state in (("3LNX", "apo"), ("3LNY", "RA-GEF2-bound")):
                item = pdb_source(code, f"Human PTP1E PDZ2, {state}", 2010, authors)
                ackredit.register_item(**item)
                ackredit.track_item(
                    item["id"],
                    roles=["data_source"],
                    context={"sha256": STRUCTURES[code]},
                )
            if args.measurements:
                import gemmi

                report["evaluation"] = score(report, args.measurements)
                credit_software(
                    ackredit,
                    "Gemmi",
                    gemmi.__version__,
                    "read the deposited amide-shift loops",
                )
                for number, state in (("34688", "apo"), ("34689", "RA-GEF2-bound")):
                    doi = f"10.13018/BMR{number}"
                    key = f"doi:{doi.lower()}"
                    ackredit.register_item(
                        id=key,
                        doi=doi,
                        type="dataset",
                        year=2022,
                        title=f"Human PTP1E PDZ2, {state}, BMRB {number}",
                        authors=[
                            "Ashkinadze, Dorothea",
                            "Kadavath, Harindranath",
                            "Riek, Roland",
                        ],
                    )
                    ackredit.track_item(
                        key, roles=["data_source"], context={"sha256": SHIFTS[number]}
                    )
                ackredit.register_item(
                    id="williamson2013:chemical-shift-perturbation",
                    type="article",
                    title="Using chemical shift perturbation to characterise ligand binding",
                    authors=["Williamson, Mike P."],
                    year=2013,
                    url="https://pubmed.ncbi.nlm.nih.gov/23962882/",
                )
                ackredit.track_item(
                    "williamson2013:chemical-shift-perturbation",
                    roles=["scientific_criterion"],
                    context={"nitrogen_weight": 0.2},
                )
            args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    else:
        report = predict(args.structures)
        if args.measurements:
            report["evaluation"] = score(report, args.measurements)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
