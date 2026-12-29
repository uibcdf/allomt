"""Find and challenge alternative residue paths on a four-node control."""

import argparse

import allomt


def run():
    import networkx as nx

    nodes = (0, 1, 2, 3)
    ref = allomt.ReceptorContext("four-residue control", "one atom per group", nodes)
    edges = ((0, 1), (1, 3), (0, 2), (2, 3))

    def model(x, y):
        matrix = (
            (1, -x, y, 0),
            (-x, 1, 0, x),
            (y, 0, 1, y),
            (0, x, y, 1),
        )
        return allomt.CommunicationModel(
            ref, nodes, edges, matrix, f"constructed correlations x={x}, y={y}"
        )

    search = allomt.compare_communication_routes(
        {"first": model(0.4, 0.2), "second": model(0.2, 0.4)},
        reference=ref,
        site_id="source",
        site_atoms=(0,),
        functional_atoms=(3,),
        graph_backend=nx,
        max_paths=2,
    )

    # Freeze both nominated routes before inspecting the contact observations.
    routes = {f"via {route.groups[1]}": route.atoms for route in search.routes}

    def ensemble(first, second):
        return allomt.RouteContactEnsemble(
            ref,
            nodes,
            (allomt.RouteContactFrame(0, first), allomt.RouteContactFrame(1, second)),
            "constructed binary contacts",
            "equal frame weights",
        )

    support = allomt.compare_ensemble_routes(
        {
            "coincident": ensemble(edges[:2], edges[2:]),
            "staggered": ensemble(edges[::2], edges[1::2]),
        },
        reference=ref,
        routes=routes,
        baseline="coincident",
        route_families={"alternatives": allomt.RouteFamily(tuple(routes), (1, 2))},
    )
    return search, support


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    if args.bibtex:
        import ackredit

        with ackredit.session("route control"), allomt.attribution():
            search, _ = run()
            if search.attribution["status"] != "recorded":
                raise RuntimeError("missing route credit")
            print(ackredit.get_attribution().report("bibtex"))
        return
    search, support = run()
    for config in search.configurations:
        print(config.label, "ranked paths", config.paths)
    for mask in search.perturbations:
        for outcome in mask.outcomes:
            if outcome.before_path != outcome.after_path:
                print(
                    outcome.configuration,
                    "mask",
                    mask.group,
                    "survivor",
                    outcome.after_path,
                )
    for name, frame_set in support.ensembles.items():
        family = support.route_families["alternatives"].ensembles[name]
        edges = [edge.support.support_in_observed for edge in frame_set.edge_support]
        print(
            name,
            "edge fractions",
            edges,
            "any full path",
            family.any_route.support_in_observed,
        )


if __name__ == "__main__":
    main()
