"""Compare product ranking and unit current through a shared relay."""

import argparse
from dataclasses import replace
from math import exp

import allomt


def control():
    nodes = (0, 1, 2, 3, 4)
    reference = allomt.ReceptorContext("shared relay", "one atom per group", nodes)
    return allomt.CommunicationModel(
        reference,
        nodes,
        ((0, 1), (1, 3), (0, 2), (2, 3), (3, 4)),
        (
            (1, 0.9, 0.5, 0, 0),
            (0.9, 1, 0.6, 0.3, 0.18),
            (0.5, 0.6, 1, 0.5, 0.3),
            (0, 0.3, 0.5, 1, 0.6),
            (0, 0.18, 0.3, 0.6, 1),
        ),
        "constructed correlations on two branches with one shared relay",
    )


def run():
    import networkx as nx
    import numpy as np

    model = control()
    paths = allomt.compare_communication_routes(
        {"weighted": model},
        reference=model.receptor,
        site_id="source",
        site_atoms=(0,),
        functional_atoms=(4,),
        graph_backend=nx,
        max_paths=2,
    )
    unit = replace(
        model,
        correlations=((1,) * 5,) * 5,
        provenance="same contacts with unit conductances",
    )

    def flow(network):
        return allomt.assess_communication_flow(
            network,
            reference=model.receptor,
            source_atom=0,
            target_atom=4,
            graph_backend=nx,
            array_backend=np,
        )

    return paths, flow(model), flow(unit)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    if args.bibtex:
        import ackredit

        with ackredit.session("shared relay"), allomt.attribution():
            results = run()
            if any(result.attribution["status"] != "recorded" for result in results):
                raise RuntimeError("missing method credit")
            print(ackredit.get_attribution().report("bibtex"))
        return
    paths, weighted, unit = run()
    for route in paths.routes:
        branch = route.atoms[1]
        print(
            route.atoms,
            f"product {exp(-route.evidence[0].cost):.3f}",
            f"current {weighted.intermediate_currents[branch]:.6f}",
            f"unit control {unit.intermediate_currents[branch]:.6f}",
        )
    print(f"shared edge (3, 4) current {weighted.edge_currents[3, 4]:.6f}")


if __name__ == "__main__":
    main()
