"""Run violin community controls and an optional saved villin GNM comparison."""

import argparse
import hashlib
from itertools import combinations
from pathlib import Path

import allomt

VILLIN = "701372a9749186302717c0c85027e6177bebdeb43a09620f43b930f692898959"


def control_models():
    """Construct six-node motion models while keeping every contact fixed."""
    nodes = tuple(range(6))
    reference = allomt.ReceptorContext("six nodes", "A", (11, 12, 13, 13, 14, 15))
    contacts = tuple(combinations(nodes, 2))

    def model(group, tied=False):
        cross = [e for e in contacts if (e[0] in group) != (e[1] in group)]
        # A geometric progression gives every cross-group path a unique
        # strongest link until that link is removed. The tied case does not.
        strengths = {e: 0.1 if tied else -0.12 * 0.25**i for i, e in enumerate(cross)}
        matrix = tuple(
            tuple(
                1.0 if i == j else strengths.get((min(i, j), max(i, j)), 0.8)
                for j in nodes
            )
            for i in nodes
        )
        return allomt.CommunicationModel(
            reference,
            nodes,
            contacts,
            matrix,
            f"constructed groups, first {group}, tied cross correlations {tied}",
        )

    return reference, {
        "before": model((0, 1, 2)),
        "after": model((0, 2, 3)),
        "tied": model((0, 1, 2), True),
    }


def controls(tie_break="first"):
    """Compare the fixed-contact controls under the specified tie rule."""
    import networkx as nx

    reference, models = control_models()
    return allomt.compare_violin_communities(
        models,
        reference=reference,
        graph_backend=nx,
        backbone_sidechains=[(2, 3)],
        tie_break=tie_break,
    )


def villin_system(path):
    """Read frame zero on the checked MolSysMT atom axis."""
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != VILLIN:
            raise ValueError("expected the pinned MolSysMT villin trajectory")
    import molsysmt as msm

    system = msm.convert(str(path), to_form="molsysmt.MolSys", structure_indices=0)
    groups = msm.get(system, element="atom", group_index=True)
    receptor = allomt.ReceptorContext(
        f"{path.name} sha256 {VILLIN}", "villin, frame 0", groups
    )
    return system, receptor


def villin_models(path):
    """Use one stored frame. The two cutoffs are alternative model settings."""
    import elastnetmt as enm
    import molsysmt as msm

    system, receptor = villin_system(path)
    models, credits = {}, []
    for cutoff in ("7 angstrom", "8 angstrom"):
        model = enm.GaussianNetworkModel(
            system,
            selection='atom_name=="CA"',
            cutoff=cutoff,
            pbc=False,
            engine="vectorized",
        )
        (pairs,) = msm.structure.get_contacts(
            system,
            selection=model.atom_indices,
            structure_indices=0,
            threshold=cutoff,
            pbc=False,
            output_type="pairs",
            output_indices="atom",
        )
        correlations = model.get_cross_correlations(n_modes="all")
        credits.append(model.last_attribution)
        models[cutoff] = allomt.CommunicationModel(
            receptor,
            model.atom_indices,
            pairs,
            correlations,
            f"MolSysMT {msm.__version__}, frame 0, CA contacts, no PBC, {cutoff}, "
            f"ElastNetMT {enm.__version__} GNM, vectorized, all positive modes",
        )
    return receptor, models, credits


def run(path=None, tie_break="first", *, recording=False):
    """Reuse identical input models when reversing the edge order."""
    import networkx as nx

    orders = ("first", "last") if tie_break == "both" else (tie_break,)
    results = [tuple(controls(order) for order in orders)]
    if path is not None:
        receptor, models, credits = villin_models(path)
        if recording and not all(item.get("ackredit") for item in credits):
            raise RuntimeError("ElastNetMT method credit was not captured")
        results.append(
            tuple(
                allomt.compare_violin_communities(
                    models, reference=receptor, graph_backend=nx, tie_break=order
                )
                for order in orders
            )
        )
    return results


def agreement(first, last):
    """Count changes shared in each direction and those that reverse."""
    joined, separated = set(first.joined), set(first.separated)
    other_joined, other_separated = set(last.joined), set(last.separated)
    return (
        len(joined & other_joined),
        len(separated & other_separated),
        len(joined & other_separated) + len(separated & other_joined),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--villin", type=Path, help="MolSysMT traj_chicken_villin_HP35_solvated.h5"
    )
    parser.add_argument(
        "--tie-break", choices=("first", "last", "both"), default="first"
    )
    parser.add_argument(
        "--bibtex", action="store_true", help="Export the recorded methods"
    )
    args = parser.parse_args()
    if args.bibtex:
        from contextlib import ExitStack

        import ackredit

        with ackredit.session("violin"), allomt.attribution(), ExitStack() as stack:
            if args.villin:
                import elastnetmt

                stack.enter_context(elastnetmt.attribution())
            results = run(args.villin, args.tie_break, recording=True)
            if any(
                r.attribution["status"] != "recorded"
                for group in results
                for r in group
            ):
                parser.error("Incomplete recording. Check the result attribution.")
            print(ackredit.get_attribution().report("bibtex"))
        return

    for group in run(args.villin, args.tie_break):
        show(group)


def show(results):
    for result in results:
        print(f"Tied edges resolved with {result.tie_break!r} in reference order")
        print(
            "model            contacts   weighted k, Q    contact k, Q     bridge groups"
        )
        for row in result.configurations:
            w, c = row.weighted.selected, row.contact_only.selected
            print(
                f"{row.label:16} {len(row.contacts):8} "
                f"{len(w.communities):5} {w.modularity:8.4f} "
                f"{len(c.communities):6} {c.modularity:8.4f}     "
                f"{row.weighted.bridging_groups if result.backbone_sidechains else 'not assessed'}"
            )
            if row.label == "tied":
                print("    tied partition", w.communities)
    a, b = results[0].configurations[:2]
    for contact_only in (False, True):
        kind = "contacts" if contact_only else "weighted"
        changes = []
        for result in results:
            change = result.changes(a.label, b.label, contact_only=contact_only)
            changes.append(change)
            print(
                f"{a.label} -> {b.label} ({kind}, {result.tie_break})  {len(change.joined)} joined, "
                f"{len(change.separated)} separated, {change.comparable_pairs} comparable"
            )
        if len(changes) == 2:
            joined, separated, reversed_count = agreement(*changes)
            print(
                f"    Both orders agree on {joined} joins and {separated} splits. "
                f"{reversed_count} changes reverse."
            )


if __name__ == "__main__":
    main()
