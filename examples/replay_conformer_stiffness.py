"""Replay the documented structural tests. Emit a CSV table, optionally a bibliography."""

import argparse
import csv
import hashlib
import sys
from pathlib import Path

import elastnetmt as enm
import molsysmt as msm
import pyunitwizard as puw
from compare_violin_communities import VILLIN
from scan_violin_stiffness import network

import allomt

PDZ = {
    "7QCX": "a7761f943ef49070107550d29656eb1193356d84c1eda07884a11fda11ed791e",
    "7QCY": "0951a939ffe198b2bef51755674dab867d098b6f4fe152bcb52c3c234c0ca794",
}
TRP = "6e122c3200031b365c31805c19e3a3e08e8e17452ee2e58ebd6912970408e896"
CUTOFFS = ("7 angstrom", "8 angstrom")
CASES = ("villin", "trp_cage", "pdz2", "pdz2_communities")


def read(path, digest, count, size):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
            raise ValueError(f"unexpected input digest for {path.name}")
    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    nodes = tuple(map(int, msm.select(system, selection='atom_name=="CA"')))
    if msm.get(system, n_structures=True) != count or len(nodes) != size:
        raise ValueError("unexpected number of structures or C-alpha nodes")
    groups = msm.get(system, element="atom", group_index=True)
    ref = allomt.ReceptorContext(f"{path.name} sha256 {digest}", "receptor", groups)
    return system, nodes, ref


def check_scan(scan, size, recording):
    if recording:
        if scan.attribution["status"] != "recorded" or not all(
            e.provider_attribution.get("ackredit") for e in scan.evaluations
        ):
            raise RuntimeError("incomplete attribution")
    if hasattr(scan, "uniform_control"):
        if len(scan.uniform_control.unchanged) != size * (size - 1) // 2:
            raise ValueError("incomplete coverage of the uniform control")


def membership(changes, pair):
    for name in (
        "joined",
        "separated",
        "unchanged",
        "intermittent",
        "opposed",
        "incomplete",
    ):
        if pair in getattr(changes, name):
            return name
    raise ValueError("missing reporter pair")


def communities(sample, networks, ref, groups, pair, size, recording):
    import networkx as nx

    scan = allomt.scan_violin_stiffness(
        networks, reference=ref, groups=groups, graph_backend=nx
    )
    check_scan(scan, size, recording)
    for e in scan.effects:
        yield {
            "sample": sample,
            "group_index": e.group,
            "factor": e.factor,
            "joined": len(e.changes.joined),
            "separated": len(e.changes.separated),
            "outside_joined": len(e.outside.joined),
            "outside_separated": len(e.outside.separated),
            "reporter_change": membership(e.changes, pair) if pair else "",
            "reporter_outside": int(set(pair) <= set(e.outside_atoms)) if pair else "",
        }


def controls(case, root, recording):
    if case == "villin":
        path = root / "h5/traj_chicken_villin_HP35_solvated.h5"
        system, nodes, ref = read(path, VILLIN, 20, 36)
        indices, positions, pair = range(20), (5, 17, 29), (25, 44)
    else:
        system, nodes, ref = read(root / "h5msm/1l2y.h5msm", TRP, 38, 20)
        indices, positions, pair = (0, 12, 25, 37), (4, 14), None
    groups = tuple(ref.atom_groups[nodes[k]] for k in positions)
    for i in indices:
        sample = f"villin frame {i}" if case == "villin" else f"1L2Y model {i + 1}"
        nets = [network(system, nodes, c, index=i, sample=sample) for c in CUTOFFS]
        yield from communities(sample, nets, ref, groups, pair, len(nodes), recording)


def distances(system, a, b):
    result = msm.structure.get_distances(
        system,
        selection=[a],
        selection_2=[b],
        structure_indices="all",
        pbc=False,
        use_gpu=False,
        parallel=False,
        num_threads=1,
    )
    return puw.get_value(result, to_unit="angstrom")[:, 0, 0]


def pdz2(root, *, partitions, recording):
    previous = None
    for code, digest in PDZ.items():
        system, nodes, ref = read(root / f"{code}.pdb", digest, 40, 96)
        ids, names, chains = msm.get(
            system,
            element="atom",
            selection=nodes,
            group_id=True,
            group_name=True,
            chain_id=True,
        )
        axis = (tuple(names), nodes, ref.atom_groups)
        if (
            tuple(map(int, ids)) != tuple(range(1, 97))
            or set(chains) != {"A"}
            or tuple(names[i] for i in (8, 37, 71)) != ("VAL", "LYS", "LYS")
            or (previous is not None and axis != previous)
        ):
            raise ValueError("unexpected PDZ2 residue mapping")
        previous = axis
        groups = (ref.atom_groups[nodes[8]],)
        pair = (nodes[37], nodes[71])
        if partitions:
            sample = f"{code} model 1"
            nets = [network(system, nodes, CUTOFFS[0], sample=sample)]
            yield from communities(
                sample, nets, ref, groups, pair, len(nodes), recording
            )
            continue
        nz = {
            ref.atom_groups[i]: int(i)
            for i in msm.select(system, selection='atom_name=="NZ"')
        }
        ca_distance = distances(system, *pair)
        nz_distance = distances(system, *(nz[ref.atom_groups[a]] for a in pair))
        labels = {f"{code} model {i + 1}": i for i in range(40)}
        nets = [
            network(system, nodes, c, index=i, sample=label)
            for label, i in labels.items()
            for c in CUTOFFS
        ]
        scan = allomt.scan_stiffness_reporters(
            nets, reference=ref, groups=groups, pairs=[pair]
        )
        check_scan(scan, len(nodes), recording)
        modified = {
            (e.replicate, e.setting, e.label): len(e.modified_contacts)
            for e in scan.evaluations
        }
        for e in scan.effects:
            for obs in e.correlations:
                i = labels[obs.replicate]
                yield {
                    "pdb": code,
                    "model": i + 1,
                    "cutoff_angstrom": obs.setting.split()[0],
                    "factor": e.factor,
                    "springs": modified[obs.replicate, obs.setting, e.label],
                    "outside_panel": int(set(pair) <= set(e.outside_atoms)),
                    "contact": int(obs.contact),
                    "ca_angstrom": f"{ca_distance[i]:.6f}",
                    "nz_angstrom": f"{nz_distance[i]:.6f}",
                    "before": f"{obs.before:.9f}",
                    "after": f"{obs.after:.9f}",
                    "difference": f"{obs.difference:.9f}",
                }


def rows(case, root, recording=False):
    if case not in CASES:
        raise ValueError("unknown conformer case")
    if case in ("villin", "trp_cage"):
        return list(controls(case, root, recording))
    return list(pdz2(root, partitions=case == "pdz2_communities", recording=recording))


def sources(case):
    """The application credits deposited data separately from the perturbation."""
    if case == "villin":
        yield {
            "id": f"sha256:{VILLIN}",
            "type": "dataset",
            "title": "MolSysMT solvated chicken villin trajectory",
            "url": "https://git.uibcdf.org/MolI/molsysmt/src/commit/950998d1e4703c7ba29ae48ba357726a6b30ad0e/molsysmt/data/h5/traj_chicken_villin_HP35_solvated.h5",
        }
        return
    if case == "trp_cage":
        authors = ["Neidigh, J.W.", "Fesinmeyer, R.M.", "Andersen, N.H."]
        entries = {"1L2Y": "NMR structure of Trp-cage miniprotein construct TC5b"}
        year = 2002
    else:
        authors = [
            "Ashkinadze, D.",
            "Kadavath, H.",
            "Chi, C.",
            "Friedmann, M.",
            "Strotz, D.",
            "Kumari, P.",
            "Minges, M.",
            "Cadalbert, R.",
            "Koenigl, S.",
            "Guentert, P.",
            "Voegeli, B.",
            "Riek, R.",
        ]
        entries = {
            "7QCX": "Two-state liquid NMR structure of a PDZ2 domain from hPTP1E, apo form",
            "7QCY": "Two-state liquid NMR structure of a PDZ2 domain from hPTP1E, complexed with RA-GEF2 peptide",
        }
        year = 2022
        # Source of the choice of the two lysines, separate from the PDB depositors.
        yield {
            "id": "doi:10.1038/s41467-022-33687-x",
            "type": "article",
            "doi": "10.1038/s41467-022-33687-x",
            "title": "Atomic resolution protein allostery from the multi-state structure of a PDZ domain",
            "authors": [
                *authors[:2],
                "Pokharna, A.",
                "Chi, C.N.",
                *authors[3:8],
                "Königl, S.",
                "Güntert, P.",
                "Vögeli, B.",
                "Riek, R.",
            ],
            "year": 2022,
            "journal": "Nature Communications",
            "volume": "13",
            "pages": "6232",
        }
        yield {
            "id": "doi:10.1371/journal.pone.0265194",
            "type": "article",
            "doi": "10.1371/journal.pone.0265194",
            "title": "SenseNet, a tool for analysis of protein structure networks obtained from molecular dynamics simulations",
            "authors": ["Schneider, Markus", "Antes, Iris"],
            "year": 2022,
            "journal": "PLOS ONE",
            "volume": "17",
            "pages": "e0265194",
        }
    for code, title in entries.items():
        doi = f"10.2210/pdb{code}/pdb"
        yield {
            "id": f"doi:{doi.lower()}",
            "type": "dataset",
            "title": title,
            "doi": doi,
            "year": year,
            "authors": authors,
        }


def credit_inputs(ackredit, case):
    with ackredit.scope("conformer_stiffness." + case):
        for source in sources(case):
            ackredit.register_item(**source)
            ackredit.track_item(
                source["id"],
                roles=["data_source"],
                context={
                    "case": case,
                    "use": {
                        "10.1038/s41467-022-33687-x": "Lys38 and Lys72 reporter choice",
                        "10.1371/journal.pone.0265194": "Val9 location on the first beta strand",
                    }.get(source.get("doi"), "coordinates"),
                },
            )
        software = f"software:molsysmt:{msm.__version__}"
        ackredit.register_item(
            id=software,
            type="software",
            title="MolSysMT",
            version=msm.__version__,
            url="https://github.com/uibcdf/molsysmt",
        )
        ackredit.track_item(
            software,
            roles=["executed_software"],
            context={"software": "MolSysMT", "version": msm.__version__},
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES)
    parser.add_argument(
        "root", type=Path, help="MolSysMT data directory or PDZ2 structures directory"
    )
    parser.add_argument(
        "--bibtex", type=Path, help="also save the recorded bibliography in a new file"
    )
    args = parser.parse_args()
    if args.bibtex:
        import ackredit

        with ackredit.session(args.case), allomt.attribution(), enm.attribution():
            result = rows(args.case, args.root, recording=True)
            credit_inputs(ackredit, args.case)
            bib = ackredit.get_attribution().report("bibtex")
        with args.bibtex.open("x", encoding="utf-8") as stream:
            stream.write(bib)
    else:
        result = rows(args.case, args.root)
    writer = csv.DictWriter(sys.stdout, fieldnames=result[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)


if __name__ == "__main__":
    main()
