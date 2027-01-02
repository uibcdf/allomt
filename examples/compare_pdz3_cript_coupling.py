"""Compare structure-only scores with published PDZ3–CRIPT coupling cycles."""

import argparse
import json
import re
from contextlib import nullcontext
from hashlib import sha256
from math import isclose, isfinite, log
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from _conformer_sources import credit_software, pdb_source, verify_digest

import allomt
from allomt._references import NETWORK

STRUCTURE_SHA = "70efbab006a296cc9dd71cbf5f502687f903e534361f2fd6a21b339580664ed1"
WORKBOOK_SHA = "2588a195a9a8064ede1b14920f5e71548527fd6953c1ea817484b488ed708132"
CUTOFFS = (8, 7, 9)
PROBES = {"P-3": (6, "GLN"), "P-2": (7, "THR")}
EXCLUSIONS = {337: "reference F337W mismatch", 400: "reported outcome previously seen"}
SCORES = (
    "weighted_route",
    "weighted_conductance",
    "unit_hops",
    "unit_conductance",
    "ca_distance",
)
DOI = "10.1073/pnas.2007201117"
TITLE = "Supertertiary protein structure affects an allosteric network"
AUTHORS = ["Laursen, Louise", "Kliche, Johanna", "Gianni, Stefano", "Jemth, Per"]
SHEET = "Dataset S1B (6 AA CRIPT PDZ)"
THERMAL_ENERGY = 0.562  # kcal/mol, workbook formula in columns K and L
AA_CODES = dict(
    zip(
        "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
        "ACDEFGHIKLMNPQRSTVWY",
        strict=True,
    )
)


def _reference(path, msm):
    verify_digest(path, STRUCTURE_SHA)
    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    fields = msm.get(
        system,
        element="atom",
        chain_id=True,
        group_id=True,
        group_name=True,
        group_index=True,
        group_type=True,
        atom_type=True,
        atom_name=True,
        alternate_location=True,
        output_type="dictionary",
    )
    if fields["alternate_location"] and fields["alternate_location"][0]:
        raise ValueError("unexpected alternate conformations in the pinned template")
    residues = {"A": {}, "B": {}}
    heavy = {"A": [], "B": []}
    for atom, chain in enumerate(fields["chain_id"]):
        if chain not in residues or fields["group_type"][atom] != "amino acid":
            continue
        number = int(fields["group_id"][atom])
        if fields["atom_type"][atom] not in ("H", "D"):
            heavy[chain].append(atom)
        if fields["atom_name"][atom] == "CA":
            if number in residues[chain]:
                raise ValueError(f"duplicate C-alpha at {chain}:{number}")
            residues[chain][number] = (atom, str(fields["group_name"][atom]))
    peptide = residues["B"]
    if tuple((n, name) for n, (_, name) in peptide.items()) != (
        (5, "LYS"),
        (6, "GLN"),
        (7, "THR"),
        (8, "SER"),
        (9, "VAL"),
    ):
        raise ValueError("expected observed CRIPT KQTSV with validated probe numbering")
    if residues["A"][337][1] != "PHE":
        raise ValueError("expected the Phe337 template used in the frozen comparison")
    ref = allomt.ReceptorContext(
        f"1BE9 sha256 {STRUCTURE_SHA}",
        "observed PDZ3 chain A and CRIPT chain B",
        fields["group_index"],
    )
    return system, ref, residues, heavy, fields["group_id"]


def _model_scores(model, ref, nodes, receptor, probes, distances, nx, np):
    # Obtain the same eligible edges and route costs that AlloMT uses internally.
    flow = allomt.assess_communication_flow(
        model,
        reference=ref,
        source_atom=probes["P-3"],
        target_atom=next(iter(receptor.values()))[0],
        graph_backend=nx,
        array_backend=np,
    )
    graph = nx.Graph()
    graph.add_nodes_from(nodes)
    graph.add_edges_from(
        (
            step.atoms[0],
            step.atoms[1],
            {"cost": step.cost, "conductance": abs(step.correlation)},
        )
        for step in flow.contacts
        if step.status == "eligible"
    )
    axis = {atom: i for i, atom in enumerate(nodes)}
    result = {}
    for probe, source in probes.items():
        hops = nx.single_source_shortest_path_length(graph, source)
        connected = graph.subgraph(hops)
        costs = nx.single_source_dijkstra_path_length(connected, source, weight="cost")
        weighted = nx.resistance_distance(
            connected, nodeA=source, weight="conductance", invert_weight=False
        )
        unit = nx.resistance_distance(connected, nodeA=source)
        result[probe] = {
            number: {
                "weighted_route": -costs[atom] if atom in hops else None,
                "weighted_conductance": 1 / weighted[atom] if atom in hops else None,
                "unit_hops": -hops[atom] if atom in hops else None,
                "unit_conductance": 1 / unit[atom] if atom in hops else None,
                "ca_distance": -float(distances[axis[source], axis[atom]]),
            }
            for number, (atom, _) in receptor.items()
        }
    return result


def predict(path):
    """Score the complete structural axis before opening the separate assay input."""
    import elastnetmt as enm
    import molsysmt as msm
    import networkx as nx
    import numpy as np
    import pyunitwizard as puw

    system, ref, residues, heavy, numbers = _reference(path, msm)
    receptor = residues["A"]
    probes = {probe: residues["B"][number][0] for probe, (number, _) in PROBES.items()}
    nodes = tuple(atom for chain in residues.values() for atom, _ in chain.values())
    distances = msm.structure.get_distances(
        system,
        selection=nodes,
        structure_indices=0,
        pbc=False,
        parallel=False,
        use_gpu=False,
    )
    distances = puw.get_value(distances, to_unit="angstrom")[0]
    interface = msm.structure.get_distances(
        system,
        selection=heavy["A"],
        selection_2=heavy["B"],
        structure_indices=0,
        pbc=False,
        parallel=False,
        use_gpu=False,
    )
    interface = puw.get_value(interface, to_unit="angstrom")[0]
    minimum = {}
    for atom, distance in zip(heavy["A"], interface.min(axis=1), strict=True):
        number = int(numbers[atom])
        minimum[number] = min(minimum.get(number, float("inf")), float(distance))

    panels = {}
    for cutoff in CUTOFFS:
        threshold = f"{cutoff} angstrom"
        gnm = enm.GaussianNetworkModel(
            system,
            selection=f"atom_index in {list(nodes)}",
            cutoff=threshold,
            pbc=False,
            engine="vectorized",
        )
        if tuple(gnm.atom_indices) != nodes:
            raise ValueError("model changed the frozen atom axis")
        (contacts,) = msm.structure.get_contacts(
            system,
            selection=nodes,
            structure_indices=0,
            threshold=threshold,
            pbc=False,
            output_type="pairs",
            output_indices="atom",
        )
        model = allomt.CommunicationModel(
            ref,
            nodes,
            tuple(map(tuple, contacts)),
            gnm.get_cross_correlations(n_modes="all"),
            f"1BE9 C-alpha GNM and contacts at {threshold}, no PBC",
        )
        panels[cutoff] = {
            "contacts": len(contacts),
            "scores": _model_scores(
                model, ref, nodes, receptor, probes, distances, nx, np
            ),
        }
    return {
        "structure_sha256": STRUCTURE_SHA,
        "receptor": {
            n: {"name": name, "minimum_peptide_heavy_distance_angstrom": minimum[n]}
            for n, (_, name) in receptor.items()
        },
        "peptide": {n: name for n, (_, name) in residues["B"].items()},
        "excluded_positions": EXCLUSIONS,
        "cutoffs": panels,
    }


def _read_sheet(path):
    verify_digest(path, WORKBOOK_SHA)
    with ZipFile(path) as source:
        book = ElementTree.fromstring(source.read("xl/workbook.xml"))
        links = ElementTree.fromstring(source.read("xl/_rels/workbook.xml.rels"))
        sheet = next(s for s in book.findall(".//{*}sheet") if s.get("name") == SHEET)
        key = next(
            value for name, value in sheet.attrib.items() if name.endswith("}id")
        )
        target = next(row.get("Target") for row in links if row.get("Id") == key)
        labels = [
            "".join(t.text or "" for t in label.findall(".//{*}t"))
            for label in ElementTree.fromstring(source.read("xl/sharedStrings.xml"))
        ]
        table = ElementTree.fromstring(source.read(f"xl/{target}"))
        rows = {}
        for row in table.findall(".//{*}row"):
            cells = {}
            for cell in row.findall("{*}c"):
                value = cell.findtext("{*}v")
                if value is not None:
                    cells[cell.get("r").rstrip("0123456789")] = (
                        labels[int(value)] if cell.get("t") == "s" else value
                    )
            rows[int(row.get("r"))] = cells
    return rows


def _finite_cell(row, column):
    value = row.get(column)
    if value in (None, "", "ND"):
        return None
    number = float(value)
    if not isfinite(number):
        raise ValueError(f"nonfinite value in workbook column {column}")
    return number


def _cycle(arms, estimate, uncertainty, factor):
    if any(kd is None for kd in arms) or estimate is None:
        return None
    wt, receptor, peptide, double = arms
    if min(arms) <= 0 or (uncertainty is not None and uncertainty < 0):
        raise ValueError("invalid Kd or coupling uncertainty")
    ratio = (receptor * peptide) / (wt * double)
    reconstructed = THERMAL_ENERGY * log(ratio)
    if factor is None or not isclose(ratio, factor, rel_tol=1e-10):
        raise ValueError(
            "four-arm Kd ratio does not match the author's coupling factor"
        )
    if not isclose(reconstructed, estimate, rel_tol=1e-10, abs_tol=1e-12):
        raise ValueError("four-arm Kd reconstruction disagrees with the workbook")
    return {
        "kd_micromolar": dict(
            zip(("reference", "receptor", "peptide", "double"), arms, strict=True)
        ),
        "coupling_kcal_mol": estimate,
        "reported_error_kcal_mol": uncertainty,
        "reconstructed_coupling_kcal_mol": reconstructed,
    }


def _couplings(rows):
    if rows[1]["B"] != "CRIPT 6 AA" or rows[2]["G"] != "Kd (µM)":
        raise ValueError("unexpected CRIPT control block")
    references = {rows[row]["B"]: row for row in range(10, 42)}
    for probe, header in (("P-3", 43), ("P-2", 85)):
        if rows[header]["B"] != f"CRIPT{probe} 6AA":
            raise ValueError(f"unexpected peptide identity at row {header}")
        if rows[header + 1]["K"] != "DDDG (kcal/mol)" or any(
            rows[row]["B"] != "average" for row in (9, header + 8)
        ):
            raise ValueError("unexpected coupling heading or shared reference row")
        double_rows = range(header + 9, header + 41)
        if {rows[row]["B"] for row in double_rows} != set(references):
            raise ValueError("protein mutation panel differs across peptide conditions")
        for row in double_rows:
            label = rows[row]["B"]
            arms = tuple(
                _finite_cell(rows[j], "G")
                for j in (9, references[label], header + 8, row)
            )
            yield (
                probe,
                label,
                (9, references[label], header + 8, row),
                _cycle(
                    arms,
                    _finite_cell(rows[row], "K"),
                    _finite_cell(rows[row], "L"),
                    _finite_cell(rows[row], "I"),
                ),
            )


def _eligibility(forecast, label, probe, cycle):
    match = re.fullmatch(r"([A-Z])([0-9]+)([A-Z])", label)
    if match is None:
        return None, ["ambiguous mutation label"]
    reference, position, substitution = match.groups()
    if reference == substitution:
        return position, ["identical reference and substitution"]
    reasons = []
    residue = forecast["receptor"].get(position)
    if residue is None or AA_CODES.get(residue["name"]) != reference:
        reasons.append("unmapped or mismatched reference residue")
    elif residue["minimum_peptide_heavy_distance_angstrom"] <= 4.5:
        reasons.append("direct peptide contact")
    if int(position) in EXCLUSIONS:
        reasons.append(EXCLUSIONS[int(position)])
    if cycle is None:
        reasons.append("incomplete cycle")
    if residue is not None and any(
        panel["scores"][probe][position][score] is None
        for panel in forecast["cutoffs"].values()
        for score in SCORES
    ):
        reasons.append("not scored by every model")
    return position, reasons


def evaluate(forecast_path, workbook_path):
    """Join published cycles to precomputed scores and compare rank associations."""
    from scipy.stats import spearmanr

    payload = forecast_path.read_bytes()
    forecast = json.loads(payload)
    if forecast["structure_sha256"] != STRUCTURE_SHA or set(forecast["cutoffs"]) != {
        str(cutoff) for cutoff in CUTOFFS
    }:
        raise ValueError("unexpected frozen structure or cutoff set")
    observations = {probe: [] for probe in PROBES}
    for probe, label, sheet_rows, cycle in _couplings(_read_sheet(workbook_path)):
        position, reasons = _eligibility(forecast, label, probe, cycle)
        observations[probe].append(
            {
                "variant": label,
                "position": position,
                "source_rows": sheet_rows,
                "cycle": cycle,
                "excluded_by": reasons,
            }
        )
    comparisons = {}
    for cutoff in CUTOFFS:
        comparisons[cutoff] = {}
        for probe, rows in observations.items():
            scores = forecast["cutoffs"][str(cutoff)]["scores"][probe]
            eligible = [row for row in rows if not row["excluded_by"]]
            observed = [abs(row["cycle"]["coupling_kcal_mol"]) for row in eligible]
            metrics = {}
            for name in SCORES:
                values = [scores[row["position"]][name] for row in eligible]
                unique = len(set(values))
                rank = (
                    float(spearmanr(values, observed).statistic)
                    if len(values) >= 3 and unique > 1 and len(set(observed)) > 1
                    else None
                )
                metrics[name] = {"spearman": rank, "unique_scores": unique}
            comparisons[cutoff][probe] = {
                "eligible": len(eligible),
                "distinct_absolute_couplings": len(set(observed)),
                "rank_comparison": metrics,
            }
    return {
        "study_doi": DOI,
        "source_sheet": SHEET,
        "workbook_sha256": WORKBOOK_SHA,
        "forecast_sha256": sha256(payload).hexdigest(),
        "observations": observations,
        "comparison": comparisons,
    }


def _cite(ackredit, mode):
    if mode == "predict":
        import elastnetmt
        import molsysmt
        import pyunitwizard

        source = pdb_source(
            "1BE9",
            "PDZ3 from PSD-95 in complex with CRIPT",
            1998,
            [
                "Doyle, D. A.",
                "Lee, A.",
                "Lewis, J.",
                "Kim, E.",
                "Sheng, M.",
                "MacKinnon, R.",
            ],
        )
        ackredit.register_item(**source)
        ackredit.track_item(source["id"], roles=["data_source"])
        for name, module in (("molsysmt", molsysmt), ("pyunitwizard", pyunitwizard)):
            credit_software(
                ackredit, name, module.__version__, "structure and distance preparation"
            )
        software_id = f"software:elastnetmt:{elastnetmt.__version__}"
        ackredit.register_item(
            id=software_id,
            type="software",
            title="ElastNetMT",
            version=elastnetmt.__version__,
            url="https://github.com/uibcdf/elastnetmt",
        )
        ackredit.track_item(
            software_id,
            roles=["executed_software"],
            context={"use": "GNM correlations"},
        )
        ackredit.register_item(**NETWORK)
        ackredit.track_item(
            NETWORK["id"],
            roles=["method"],
            context={
                "use": "negative log absolute correlation path costs on the GNM graph"
            },
        )
        identifier = "doi:10.1007/BF01164627"
        ackredit.register_item(
            id=identifier,
            doi="10.1007/BF01164627",
            type="article",
            title="Resistance distance",
            authors=["Klein, Douglas J.", "Randić, Milan"],
            year=1993,
        )
        ackredit.track_item(
            identifier,
            roles=["method"],
            context={
                "use": "inverse resistance with weighted and unit edge conductances"
            },
        )
    else:
        import scipy
        from compare_gck_covariation import cite as cite_gck

        identifier = f"doi:{DOI}"
        ackredit.register_item(
            id=identifier,
            doi=DOI,
            type="article",
            title=TITLE,
            authors=AUTHORS,
            year=2020,
        )
        ackredit.track_item(
            identifier,
            roles=["data_source", "method"],
            context={
                "use": "published cycles and matched four-arm coupling calculation"
            },
        )
        cite_gck(ackredit, "association")
        credit_software(
            ackredit,
            "scipy",
            scipy.__version__,
            "Spearman correlation for matched scored variants",
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("predict", "evaluate"))
    parser.add_argument("input", type=Path)
    parser.add_argument("--forecast", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path, required=True)
    args = parser.parse_args()
    if args.mode == "evaluate" and args.forecast is None:
        parser.error("evaluate requires --forecast")

    import ackredit

    mechanical_credit = nullcontext()
    if args.mode == "predict":
        import elastnetmt

        mechanical_credit = elastnetmt.attribution()
    with (
        ackredit.session(f"PDZ3 CRIPT {args.mode}"),
        allomt.attribution(),
        mechanical_credit,
    ):
        result = (
            predict(args.input)
            if args.mode == "predict"
            else evaluate(args.forecast, args.input)
        )
        _cite(ackredit, args.mode)
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
