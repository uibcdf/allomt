"""Compare modeled position masking with measured hLPYK allosteric effects."""

import argparse
import json
from collections import Counter
from dataclasses import replace
from math import isfinite, log
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree
from zipfile import ZipFile

from _conformer_sources import credit_software, pdb_source, verify_digest

import allomt

BOOK_SHA = "eecff4b10ea39aeed45bb331c476980093eae7043a638688878521bc063cc329"
TEMPLATES = {
    "4IMA": ("0efcab89c61b7ec56da2f850c7fa51db80289e090ff4ef3e3d9cf577028d12c7", 436),
    "4IP7": ("7b9937d27f851094586a07635e2f4de48d3d36a98c4bc27f1232c3cb015e3a1b", 12),
}
CHAINS = "ABCD"
PMID = "28407397"
NOMINEES = 20
MODES = 32
DATA = "pyk-substitutionome:v4:workbook"
STUDY = "doi:10.1002/humu.23231"


def _sheet(path):
    verify_digest(path, BOOK_SHA)
    with ZipFile(path) as archive:
        book = ElementTree.fromstring(archive.read("xl/workbook.xml"))
        links = ElementTree.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
        sheet = next(
            s for s in book.findall(".//{*}sheet") if s.get("name") == "hLPYK variants"
        )
        key = next(
            value for name, value in sheet.attrib.items() if name.endswith("}id")
        )
        target = next(
            item.get("Target") for item in links if item.get("Id") == key
        ).lstrip("/")
        if not target.startswith("xl/"):
            target = f"xl/{target}"
        words = [
            "".join(term.text or "" for term in item.findall(".//{*}t"))
            for item in ElementTree.fromstring(archive.read("xl/sharedStrings.xml"))
        ]
        table = ElementTree.fromstring(archive.read(target))
        for row in table.findall(".//{*}row"):
            cells = {}
            for cell in row.findall("{*}c"):
                value = cell.findtext("{*}v")
                if value is not None:
                    cells[cell.get("r").rstrip("0123456789")] = (
                        words[int(value)] if cell.get("t") == "s" else value
                    )
            yield cells


def _number(value):
    try:
        number = float(value)
    except (ValueError, TypeError):
        return None
    return number if isfinite(number) and number > 0 else None


def assays(path):
    """Read the whole-protein section and its own wild-type control."""
    records = list(_sheet(path))
    if not any(r.get("B") == "PMID" and r.get("P") == "Qax-FBP" for r in records):
        raise ValueError("unexpected workbook columns")
    heading = f"Whole protein alanine scan PMID {PMID}"
    first = next(i for i, row in enumerate(records) if row.get("B") == heading)
    last = next(
        i
        for i in range(first + 1, len(records))
        if records[i].get("B") and not records[i].get("A")
    )
    rows = records[first + 1 : last]
    wt = [row for row in rows if row.get("I") == f"Wild Type_for_{PMID}"]
    if len(wt) != 1 or _number(wt[0].get("P")) is None:
        raise ValueError("expected one measured wild-type Qax")
    wt = wt[0]
    baseline = _number(wt["P"])
    states = Counter()
    observations = {}
    positions = set()
    for row in rows:
        if row is wt:
            continue
        if row.get("J") != "A" or row.get("K") not in ("", None):
            states["other_construct"] += 1
            continue
        position = int(row["I"])
        if position in positions or row.get("H") != row["I"]:
            raise ValueError("ambiguous mutation position in the assay")
        positions.add(position)
        qax = _number(row.get("P"))
        basal = _number(row.get("L"))
        notes = row.get("V", "").lower()
        marker = (row.get("P") or "").strip().lower()
        if basal == 63 and qax in (None, 1):
            status = "inactive_or_unmeasurable_basal"
        elif qax is None:
            if any(
                term in notes or term in marker
                for term in ("no activity", "inactive", "dead")
            ):
                status = "inactive"
            elif any(
                term in notes or term in marker
                for term in ("no plateau", "nonsatur", "not saturated", "saturate")
            ):
                status = "nonsaturating"
            elif "no response" in notes or "no response" in marker:
                status = "no_response_unresolved"
            else:
                status = "missing_or_unquantified"
        elif basal is None:
            status = "missing_basal_affinity"
        else:
            status = "measured_neutral" if qax == 1 else "quantified"
            observations[position] = (row["G"], abs(log(qax) - log(baseline)), basal)
        states[status] += 1
    return observations, dict(states), baseline, _number(wt.get("L"))


def _axes(path, msm, puw):
    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    fields = msm.get(
        system,
        element="atom",
        group_index=True,
        group_id=True,
        group_name=True,
        chain_id=True,
        atom_name=True,
        atom_type=True,
        alternate_location=True,
        output_type="dictionary",
    )
    nodes, protein, ligands = {}, {}, {}
    for atom, (chain, number, residue, name, element) in enumerate(
        zip(
            *(
                fields[key]
                for key in (
                    "chain_id",
                    "group_id",
                    "group_name",
                    "atom_name",
                    "atom_type",
                )
            ),
            strict=True,
        )
    ):
        if chain not in CHAINS or element in ("H", "D"):
            continue
        if residue in ("FBP", "FLC"):
            ligands.setdefault((chain, residue), []).append(atom)
        elif str(number).isdigit() and 1 <= int(number) <= 543:
            label = str(chain), int(number)
            protein[atom] = label
            if name == "CA":
                if label in nodes:
                    raise ValueError("ambiguous C-alpha atom")
                nodes[label] = atom
    if len(ligands) != 8:
        raise ValueError("expected FBP and citrate in each crystal subunit")
    alternatives = fields["alternate_location"][0]
    selected = [
        atom
        for atom in (*protein, *(a for group in ligands.values() for a in group))
        if atom in alternatives
    ]
    choices = []
    for atom in selected:
        names = alternatives[atom]["location_id"]
        choices.append("A" if "A" in names else min(names))
    if selected:
        msm.build.solve_atoms_with_alternate_location(
            system, selection=selected, location_id=choices
        )

    node_atoms = tuple(nodes.values())
    ligand_atoms = [atom for atoms in ligands.values() for atom in atoms]
    (distance,) = puw.get_value(
        msm.structure.get_distances(
            system,
            selection=list(protein),
            selection_2=ligand_atoms,
            pbc=False,
            parallel=False,
            use_gpu=False,
            structure_indices=0,
        ),
        to_unit="angstrom",
    )
    touching = {
        position
        for (_, position), dist in zip(
            protein.values(), distance.min(axis=1), strict=True
        )
        if dist <= 4.5
    }
    protein_row = {atom: i for i, atom in enumerate(protein)}
    ligand_column = {atom: i for i, atom in enumerate(ligand_atoms)}

    def anchor(ligand):
        columns = [ligand_column[a] for a in ligands["A", ligand]]
        return min(
            (atom for (chain, _), atom in nodes.items() if chain == "A"),
            key=lambda atom: min(distance[protein_row[atom], columns]),
        )

    sources = anchor("FBP"), anchor("FLC")
    inverse = {a: n for n, a in nodes.items()}
    touching.update(inverse[a][1] for a in sources)
    sequence = msm.convert(
        system,
        to_form="string:amino_acids_1",
        selection=[int(fields["group_index"][i]) for i in node_atoms],
    )
    if len(sequence) != len(nodes):
        raise ValueError("incomplete author-axis sequence")
    return (
        system,
        fields["group_index"],
        nodes,
        dict(zip(nodes, sequence, strict=True)),
        sources,
        touching,
    )


def model(path):
    import elastnetmt as enm
    import molsysmt as msm
    import networkx as nx
    import numpy as np
    import pyunitwizard as puw

    code = path.stem.upper()
    expected_digest, substitution = TEMPLATES[code]
    verify_digest(path, expected_digest)
    system, groups, nodes, sequence, (source, target), touching = _axes(path, msm, puw)
    atoms = tuple(nodes.values())
    reverse = {atom: label for label, atom in nodes.items()}
    receptor = allomt.ReceptorContext(
        f"{code} sha256 {expected_digest}", "deposited tetramer A-D", groups
    )
    cutoff = "8 angstrom"
    network = enm.GaussianNetworkModel(
        system,
        selection=f"atom_index in {list(atoms)}",
        cutoff=cutoff,
        pbc=False,
        engine="vectorized",
    )
    if tuple(network.atom_indices) != atoms:
        raise ValueError("unexpected GNM node axis")
    (contacts,) = msm.structure.get_contacts(
        system,
        selection=atoms,
        structure_indices=0,
        threshold=cutoff,
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    matrix = network.get_cross_correlations(n_modes=MODES)
    communication = allomt.CommunicationModel(
        receptor,
        atoms,
        tuple(map(tuple, contacts)),
        matrix,
        f"ElastNetMT {enm.__version__} GNM, first {MODES} positive modes, C-alpha contacts at {cutoff}",
    )
    settings = dict(
        reference=receptor,
        source_atom=source,
        target_atom=target,
        graph_backend=nx,
        array_backend=np,
    )
    flow = allomt.assess_communication_flow(communication, **settings)
    if not flow.connected:
        raise ValueError("receptor endpoint pair is disconnected")
    eligible = tuple(flow.edge_currents)
    unit = allomt.assess_communication_flow(
        replace(
            communication,
            contacts=eligible,
            correlations=np.ones_like(matrix),
            provenance="unit weights on the same eligible contacts",
        ),
        **settings,
    )
    graph = nx.Graph()
    eligible_pairs = set(eligible)
    for edge in flow.contacts:
        if edge.atoms in eligible_pairs:
            graph.add_edge(*edge.atoms, cost=edge.cost)
    path_search = allomt.compare_communication_routes(
        {"tetramer": communication},
        reference=receptor,
        site_id="FBP A",
        site_atoms=(source,),
        functional_atoms=(target,),
        graph_backend=nx,
        max_paths=1,
    )
    (baseline,) = path_search.routes
    before = baseline.evidence[0].cost
    path_atoms = baseline.atoms
    (distances,) = puw.get_value(
        msm.structure.get_distances(
            system,
            selection=atoms,
            selection_2=[source, target],
            structure_indices=0,
            pbc=False,
            parallel=False,
            use_gpu=False,
        ),
        to_unit="angstrom",
    )
    proximity = dict(zip(atoms, distances.sum(axis=1), strict=True))
    weighted_currents, unit_currents = (
        flow.intermediate_currents,
        unit.intermediate_currents,
    )
    predictions = {}
    for position in sorted({n for _, n in nodes} - touching - {substitution}):
        labels = tuple((ch, position) for ch in CHAINS)
        if not all(label in nodes for label in labels):
            continue
        copies = {nodes[label] for label in labels}
        if (
            not copies <= weighted_currents.keys()
            or len({sequence[label] for label in labels}) != 1
        ):
            continue
        if copies.isdisjoint(path_atoms):
            damage = 0.0
        else:
            damaged = nx.restricted_view(graph, copies, [])
            try:
                distance, _ = nx.bidirectional_dijkstra(
                    damaged, source, target, weight="cost"
                )
                damage = round(max(0.0, distance - before), 12)
            except nx.NetworkXNoPath:
                damage = None  # Disconnected pairs sort before finite losses.
        predictions[position] = {
            "residue": sequence[labels[0]],
            "mask": damage,
            "weighted_current": sum(weighted_currents[i] for i in copies),
            "unit_current": sum(unit_currents[i] for i in copies),
            "degree": mean(graph.degree[i] for i in copies),
            "proximity": -min(proximity[i] for i in copies),
        }
    return (
        {
            "code": code,
            "nodes": len(atoms),
            "edges": len(eligible),
            "anchors": [reverse[i] for i in (source, target)],
            "path": [reverse[i] for i in path_atoms],
            "predictions": predictions,
        },
        (flow, unit, path_search),
        network.last_attribution,
    )


def compare(predictions, assays):
    measured = {
        n: outcome
        for n, (residue, outcome, _) in assays.items()
        if n in predictions and predictions[n]["residue"] == residue
    }
    if len(measured) < NOMINEES:
        return {"common": len(measured), "means": None}
    methods = ("mask", "weighted_current", "unit_current", "degree", "proximity")
    nominated, means = {}, {}
    for method in methods:

        def ordering(position):
            score = predictions[position][method]
            return (float("-inf") if score is None else -score, position)

        nominated[method] = sorted(measured, key=ordering)[:NOMINEES]
        means[method] = mean(measured[n] for n in nominated[method])
    mask_values = sorted(
        (
            float("inf") if predictions[n]["mask"] is None else predictions[n]["mask"]
            for n in measured
        ),
        reverse=True,
    )
    return {
        "common": len(measured),
        "means": means,
        "nominees": nominated,
        "nonzero_mask_scores": sum(predictions[n]["mask"] != 0 for n in measured),
        "mask_tie_at_cut": len(mask_values) > NOMINEES
        and mask_values[NOMINEES - 1] == mask_values[NOMINEES],
        "passes_gain": means["mask"] >= 1.10 * max(means[k] for k in methods[1:]),
    }


def run(path, workbook):
    evidence, flows, provider = model(path)
    rows, coverage, baseline, basal = assays(workbook)
    predictions = evidence.pop("predictions")
    comparison = compare(predictions, rows)
    return (
        {
            **evidence,
            "assay_coverage": coverage,
            "wild_type_qax": baseline,
            "wild_type_basal": basal,
            "structural_positions": len(predictions),
            "result": comparison,
        },
        flows,
        provider,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("structure", type=Path)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    if args.bibtex:
        import ackredit
        import elastnetmt as enm
        import molsysmt as msm

        with (
            ackredit.session("PKLR comparison"),
            allomt.attribution(),
            enm.attribution(),
        ):
            evidence, results, provider = run(args.structure, args.workbook)
            if not all(
                r.attribution["status"] == "recorded" for r in results
            ) or not provider.get("ackredit"):
                raise RuntimeError("incomplete method credit")
            code = evidence["code"]
            title, authors = (
                (
                    "Liver pyruvate kinase C436M with citrate and FBP",
                    ["Zhang, B.", "Holyoak, T.", "Fenton, A. W."],
                )
                if code == "4IMA"
                else (
                    "Liver pyruvate kinase S12D with citrate and FBP",
                    ["Holyoak, T.", "Fenton, A. W."],
                )
            )
            item = pdb_source(code, title, 2013, authors)
            ackredit.register_item(**item)
            ackredit.track_item(item["id"], roles=["data_source"])
            ackredit.register_item(
                id=DATA,
                type="dataset",
                title="PYK-SubstitutionOME version 4 workbook",
                year=2023,
                url="https://github.com/djparente/PYK-DB",
            )
            ackredit.track_item(
                DATA, roles=["data_source"], context={"sha256": BOOK_SHA}
            )
            ackredit.register_item(
                id=STUDY,
                type="article",
                title="Whole-protein alanine-scanning mutagenesis of allostery",
                authors=["Tang, Qingling", "Fenton, Aron W."],
                journal="Human Mutation",
                year=2017,
                doi="10.1002/humu.23231",
            )
            ackredit.track_item(
                STUDY,
                roles=["data_source"],
                context={"use": "quantitative coupling assay"},
            )
            ackredit.register_item(
                id="doi:10.1093/database/baad030",
                type="article",
                title="PYK-SubstitutionOME",
                authors=[
                    "Swint-Kruse, L.",
                    "Dougherty, L. L.",
                    "Page, B.",
                    "Wu, T.",
                    "O’Neil, P. T.",
                    "Prasannan, C. B.",
                    "Timmons, C.",
                    "Tang, Q.",
                    "Parente, D. J.",
                    "Sreenivasan, S.",
                    "Holyoak, T.",
                    "Fenton, A. W.",
                ],
                year=2023,
                doi="10.1093/database/baad030",
            )
            ackredit.track_item("doi:10.1093/database/baad030", roles=["data_source"])
            credit_software(
                ackredit, "MolSysMT", msm.__version__, "Tetramer geometry and sequence"
            )
            enm_id = f"software:elastnetmt:{enm.__version__}"
            ackredit.register_item(
                id=enm_id,
                type="software",
                title="ElastNetMT",
                version=enm.__version__,
                url="https://github.com/uibcdf/elastnetmt",
            )
            ackredit.track_item(
                enm_id, roles=["executed_software"], context={"use": "GNM correlations"}
            )
            print(ackredit.get_attribution().report("bibtex"))
    else:
        evidence, _, _ = run(args.structure, args.workbook)
        print(json.dumps(evidence, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
