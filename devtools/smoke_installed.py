"""Verify an installed AlloMT communication workflow outside the checkout."""

from pathlib import Path

import networkx as nx

import allomt
from allomt import CommunicationModel, ReceptorContext, compare_communication_routes


def main():
    source = Path(__file__).resolve().parents[1] / "src"
    imported = Path(allomt.__file__).resolve()
    if imported.is_relative_to(source):
        raise RuntimeError(f"expected an installed AlloMT distribution, got {imported}")

    receptor = ReceptorContext("installed communication fixture", "A", (0, 1, 2))
    model = CommunicationModel(
        receptor,
        (0, 1, 2),
        ((0, 1), (1, 2)),
        ((1.0, 0.8, 0.0), (0.8, 1.0, 0.7), (0.0, 0.7, 1.0)),
        "three connected residues",
    )
    analysis = compare_communication_routes(
        {"model": model},
        reference=receptor,
        site_id="candidate site",
        site_atoms=(0,),
        functional_atoms=(2,),
        graph_backend=nx,
    )
    paths = tuple(route.atoms for route in analysis.routes)
    if paths != ((0, 1, 2),):
        raise RuntimeError(f"expected a route through residue 1, got {paths}")
    print(f"AlloMT installed communication workflow passed using {imported}")


if __name__ == "__main__":
    main()
