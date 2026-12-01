"""Compare contact-supported routes on the saved 1TCD candidate selections."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
import networkx as nx
from elastnetmt import AnisotropicNetworkModel

from allomt import CommunicationModel, ReceptorContext, compare_communication_routes


def main(report_path: Path, site_id: str, chain: str):
    """Build contacts and correlations with their providers, then compare routes."""
    report = json.loads(report_path.read_text())
    source = report["input"]
    fixture = Path(msm.systems["TcTIM"][source["file"]])
    if sha256(fixture.read_bytes()).hexdigest() != source["sha256"]:
        raise ValueError(
            "the 1TCD fixture and the candidate selections use different input bytes"
        )
    frame = source["structure_index"]
    system = msm.convert(fixture, to_form="molsysmt.MolSys", structure_indices=frame)
    groups = tuple(msm.get(system, element="atom", group_index=True))
    receptor = ReceptorContext(source["sha256"], "A+B", groups, structure_index=frame)

    configurations = {}
    for cutoff in (8, 10):
        model = AnisotropicNetworkModel(
            system,
            selection='atom_name == "CA"',
            cutoff=f"{cutoff} angstrom",
            pbc=False,
        )
        (pairs,) = msm.structure.get_contacts(
            system,
            selection=model.atom_indices,
            structure_indices=frame,
            threshold=f"{cutoff} angstrom",
            pbc=False,
            output_type="pairs",
            output_indices="atom",
        )
        spectrum = model.get_low_modes(10)
        for modes in (5, 10):
            label = f"{cutoff} angstrom, {modes} modes"
            configurations[label] = CommunicationModel(
                receptor,
                model.atom_indices,
                pairs,
                spectrum.get_cross_correlations(n_modes=modes),
                f"MolSysMT {msm.__version__} contact map; ElastNetMT ANM; {label}",
            )

    analysis = compare_communication_routes(
        configurations,
        reference=receptor,
        site_id=site_id,
        site_atoms=report["pockets"]["contact_atoms"][site_id],
        functional_atoms=report["receivers"][chain][100:102],
        graph_backend=nx,
        max_paths=3,
        min_abs_correlation=0.2,
    )
    print(f"{site_id} to the two software-control receivers on chain {chain}")
    for config in analysis.configurations:
        print(f"{config.label} | retained paths {len(config.paths)}")

    print("\nReference group route | Supported configurations | Ranks")
    for route in analysis.routes:
        groups_label = " -> ".join(map(str, route.groups))
        ranks = ", ".join(
            f"{row.configuration} = {row.rank}"
            for row in route.evidence
            if row.rank is not None
        )
        print(
            f"{groups_label} | {len(route.supported_in)}/{len(configurations)} | {ranks}"
        )

    for proposal in analysis.perturbations:
        print(f"\nMask reference group {proposal.group}")
        for trial in proposal.outcomes:
            outcome = (
                "retained" if trial.before_path == trial.after_path else "rerouted"
            )
            print(
                f"{trial.configuration} | {outcome} | {trial.before_cost} -> {trial.after_cost}"
            )
    return analysis


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "report", type=Path, help="report.json from the ElastNetMT 1TCD handoff"
    )
    parser.add_argument("--site", default="POC-16")
    parser.add_argument("--chain", choices=("A", "B"), default="A")
    args = parser.parse_args()
    main(args.report, args.site, args.chain)
