"""Compare residue nominations in the DHFR template before reading DL121 outcomes."""

import argparse
import json
from dataclasses import replace
from pathlib import Path

from _conformer_sources import credit_software, pdb_source, verify_digest

import allomt

DIGEST = "9958d393f69be7a3eec019cb7caa33291e995feef8b3f670bfee42b0ec40ccd7"
CUTOFFS = (8, 7, 9)
SOURCES = (121, 120)
TARGET = 27


def _prepare(path, msm):
    verify_digest(path, DIGEST)
    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    fields = msm.get(
        system,
        element="atom",
        chain_id=True,
        group_id=True,
        group_name=True,
        group_index=True,
        atom_name=True,
        alternate_location=True,
        output_type="dictionary",
    )
    atoms = [
        i
        for i, atom_name in enumerate(fields["atom_name"])
        if atom_name == "CA"
        and fields["chain_id"][i] == "A"
        and 1 <= int(fields["group_id"][i]) <= 159
    ]
    numbers = [int(fields["group_id"][i]) for i in atoms]
    if numbers != list(range(1, 160)):
        raise ValueError("expected a complete ordered DHFR chain A C-alpha axis")
    for number, name in ((27, "ASP"), (120, "GLU"), (121, "GLY")):
        if fields["group_name"][atoms[number - 1]] != name:
            raise ValueError(f"unexpected residue at position {number}")
    alternate = fields["alternate_location"][0]
    choices = [atom for atom in atoms if atom in alternate]
    if choices:
        msm.build.solve_atoms_with_alternate_location(
            system, selection=choices, location_id=["A"] * len(choices)
        )
    return system, dict(zip(numbers, atoms, strict=True)), fields["group_index"]


def run(path):
    """Return one score panel per prespecified cutoff and insertion flank."""
    import elastnetmt as enm
    import molsysmt as msm
    import networkx as nx
    import numpy as np
    import pyunitwizard as puw

    system, atoms, groups = _prepare(path, msm)
    node_atoms = tuple(atoms.values())
    number = {atom: n for n, atom in atoms.items()}
    ref = allomt.ReceptorContext(f"1RX2 sha256 {DIGEST}", "chain A, frame 0", groups)
    distances = msm.structure.get_distances(
        system,
        selection=node_atoms,
        structure_indices=0,
        pbc=False,
        parallel=False,
        use_gpu=False,
    )
    distances = puw.get_value(distances, to_unit="angstrom")[0]
    rows, results, provider_credit = [], [], []
    for cutoff in CUTOFFS:
        threshold = f"{cutoff} angstrom"
        network = enm.GaussianNetworkModel(
            system,
            selection=f"atom_index in {list(node_atoms)}",
            cutoff=threshold,
            pbc=False,
            engine="vectorized",
        )
        if tuple(network.atom_indices) != node_atoms:
            raise ValueError("unexpected GNM node axis")
        (contacts,) = msm.structure.get_contacts(
            system,
            selection=node_atoms,
            structure_indices=0,
            threshold=threshold,
            pbc=False,
            output_type="pairs",
            output_indices="atom",
        )
        contacts = tuple(map(tuple, contacts))
        correlations = network.get_cross_correlations(n_modes="all")
        provider_credit.append(network.last_attribution)
        model = allomt.CommunicationModel(
            ref,
            node_atoms,
            contacts,
            correlations,
            f"MolSysMT {msm.__version__} C-alpha contacts, {threshold}, no PBC. "
            f"ElastNetMT {enm.__version__} GNM, all positive modes.",
        )
        for source in SOURCES:
            search = allomt.compare_communication_routes(
                {"ca": model},
                reference=ref,
                site_id=f"insertion flank {source}",
                site_atoms=(atoms[source],),
                functional_atoms=(atoms[TARGET],),
                graph_backend=nx,
                max_paths=5,
            )
            settings = dict(
                reference=ref,
                source_atom=atoms[source],
                target_atom=atoms[TARGET],
                graph_backend=nx,
                array_backend=np,
            )
            flow = allomt.assess_communication_flow(model, **settings)
            eligible = tuple(flow.edge_currents or ())
            unit_model = replace(
                model,
                contacts=eligible,
                correlations=np.ones_like(correlations),
                provenance=f"unit conductance on the eligible {threshold} graph",
            )
            unit = allomt.assess_communication_flow(unit_model, **settings)
            results.extend((search, flow, unit))
            if not flow.connected or not unit.connected:
                raise ValueError(
                    f"no eligible {source} to {TARGET} route at {threshold}"
                )
            graph = nx.Graph(eligible)
            from_source = nx.single_source_shortest_path_length(graph, atoms[source])
            from_target = nx.single_source_shortest_path_length(graph, atoms[TARGET])
            paths = [
                tuple(number[atom] for atom in route)
                for route in search.configurations[0].paths
            ]
            currents, unit_currents = (
                flow.intermediate_currents,
                unit.intermediate_currents,
            )
            candidates = [
                n for n in atoms if n not in (*SOURCES, TARGET) and atoms[n] in currents
            ]

            def top_five(key):
                return sorted(candidates, key=lambda n: (key(n), n))[:5]

            def nearest(n):
                return distances[source - 1, n - 1] + distances[TARGET - 1, n - 1]

            relay = {path[-2] for path in paths}
            weighted_top = top_five(lambda n: -round(currents[atoms[n]], 12))
            rows.append(
                {
                    "cutoff_angstrom": cutoff,
                    "source": source,
                    "target": TARGET,
                    "eligible_contacts": len(eligible),
                    "current_component": len(flow.source_component),
                    "paths": paths,
                    "shared_final_edge": [min(relay), TARGET]
                    if len(relay) == 1
                    else None,
                    "current_top": [
                        [n, round(currents[atoms[n]], 10)] for n in weighted_top
                    ],
                    "current_top_off_leading_path": [
                        n for n in weighted_top if n not in paths[0]
                    ],
                    "unit_current_top": top_five(
                        lambda n: -round(unit_currents[atoms[n]], 12)
                    ),
                    "degree_top": top_five(lambda n: -graph.degree[atoms[n]]),
                    "closest_to_both": top_five(nearest),
                    "fewest_total_hops": top_five(
                        lambda n: from_source[atoms[n]] + from_target[atoms[n]]
                    ),
                }
            )
    sequence = msm.convert(
        system,
        to_form="string:amino_acids_1",
        selection=[int(groups[i]) for i in node_atoms],
    )
    if len(sequence) != len(node_atoms):
        raise ValueError("incomplete one-letter sequence on the DHFR axis")
    return rows, results, provider_credit, sequence


def credit_screen(ackredit, results, provider):
    """Add the template and provider software to the calling session."""
    import elastnetmt
    import molsysmt

    if not all(r.attribution["status"] == "recorded" for r in results):
        raise RuntimeError("missing AlloMT attribution")
    if not all(p.get("ackredit") for p in provider):
        raise RuntimeError("missing ElastNetMT attribution")
    item = pdb_source(
        "1RX2", "E. coli DHFR with folate and NADP+", 1997, ["Sawaya, Michael R."]
    )
    ackredit.register_item(**item)
    ackredit.track_item(
        item["id"], roles=["data_source"], context={"use": "DHFR template"}
    )
    credit_software(
        ackredit, "MolSysMT", molsysmt.__version__, "Mapped C-alpha geometry"
    )
    enm_id = f"software:elastnetmt:{elastnetmt.__version__}"
    ackredit.register_item(
        id=enm_id,
        type="software",
        title="ElastNetMT",
        version=elastnetmt.__version__,
        url="https://github.com/uibcdf/elastnetmt",
    )
    ackredit.track_item(
        enm_id, roles=["executed_software"], context={"use": "GNM correlations"}
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("structure", type=Path)
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    if args.bibtex:
        import ackredit
        import elastnetmt

        with (
            ackredit.session("DHFR inputs and scores"),
            allomt.attribution(),
            elastnetmt.attribution(),
        ):
            _, results, provider, _ = run(args.structure)
            credit_screen(ackredit, results, provider)
            print(ackredit.get_attribution().report("bibtex"))
        return
    rows, _, _, _ = run(args.structure)
    print(json.dumps(rows, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
