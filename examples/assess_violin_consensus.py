"""Separate parameter, edge-order and replicate effects on violin communities."""

import argparse
from contextlib import ExitStack
from itertools import product
from pathlib import Path

import networkx as nx
from compare_violin_communities import control_models, villin_models

import allomt


def controls():
    """Cross two constructed replicates, two model choices and two tie orders."""
    reference, models = control_models()
    runs = []
    for replicate, setting, order in product(
        ("A", "B"), ("original", "variant"), ("first", "last")
    ):
        by_run = {
            "before": models["before"],
            "after": models["after"],
            "tie sensitive": models["tied"],
            "setting sensitive": models["before" if setting == "original" else "after"],
            "replicate sensitive": models["before" if replicate == "A" else "after"],
            "opposite": models["after" if replicate == "A" else "before"],
        }
        result = allomt.compare_violin_communities(
            by_run,
            reference=reference,
            graph_backend=nx,
            backbone_sidechains=[(2, 3)],
            tie_break=order,
        )
        runs.append(allomt.ViolinRun(replicate, setting, result))
    return allomt.assess_violin_consensus(runs)


def villin(path, *, recording=False):
    """One frame supplies one sample, however many settings are evaluated."""
    reference, models, credits = villin_models(path)
    if recording and not all(item.get("ackredit") for item in credits):
        raise RuntimeError("ElastNetMT method credit was not captured")
    runs = []
    for (cutoff, model), order in product(models.items(), ("first", "last")):
        result = allomt.compare_violin_communities(
            {"villin": model},
            reference=reference,
            graph_backend=nx,
            tie_break=order,
        )
        runs.append(allomt.ViolinRun("frame 0", cutoff, result))
    return allomt.assess_violin_consensus(runs)


def _sensitive(view, axis):
    comparisons = [getattr(p, axis) for p in view.pairs]
    if not any(item.comparable for item in comparisons):
        return "n/a"
    return str(sum(item.different > 0 for item in comparisons))


def show(panel):
    print("Cores include singletons. Pair disagreements can involve multiple factors.")
    print("label                    graph      cores   replicate   setting   tie")
    for view in panel.maps:
        graph = "contact" if view.contact_only else "weighted"
        axes = ("by_replicate", "by_setting", "by_tie_break")
        rep, param, tie = (_sensitive(view, axis) for axis in axes)
        print(
            f"{view.label:23}  {graph:8}   {len(view.cores):5}   "
            f"{rep:9}   {param:7}   {tie}"
        )


def show_change(label, change):
    print(
        f"{label}  {len(change.joined)} join, {len(change.separated)} separate, "
        f"{len(change.unchanged)} unchanged, {len(change.intermittent)} intermittent, "
        f"{len(change.opposed)} opposite, {len(change.incomplete)} incomplete"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--villin", type=Path, help="MolSysMT villin H5 file")
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    with ExitStack() as stack:
        if args.bibtex:
            import ackredit

            stack.enter_context(ackredit.session("violin consensus"))
            stack.enter_context(allomt.attribution())
            if args.villin:
                import elastnetmt

                stack.enter_context(elastnetmt.attribution())
        panels = [controls()]
        if args.villin:
            panels.append(villin(args.villin, recording=args.bibtex))
        if args.bibtex:
            for panel in panels:
                if panel.attribution["status"] != "recorded" or any(
                    r.comparison.attribution["status"] != "recorded" for r in panel.runs
                ):
                    parser.error("Incomplete recording. Check the result attribution.")
            print(ackredit.get_attribution().report("bibtex"))
            return

    case = panels[0]
    show(case)
    show_change("before to after", case.changes("before", "after"))
    show_change("same fractions", case.changes("replicate sensitive", "opposite"))
    if args.villin:
        replay = panels[1]
        show(replay)
        view = replay.map_for("villin")
        sizes = sorted(
            (len(core) for core in view.cores if len(core) > 1), reverse=True
        )
        cutoff = {p.atoms for p in view.pairs if p.by_setting.different}
        ties = {p.atoms for p in view.pairs if p.by_tie_break.different}
        print("Weighted core sizes excluding singletons", sizes)
        print(
            f"Of {len(view.pairs)} pairs, {sum(all(p.together) for p in view.pairs)} "
            f"always cluster together. {len(cutoff | ties)} vary, "
            f"including {len(cutoff & ties)} sensitive to both factors."
        )
        labels = ("villin", "7 angstrom", "8 angstrom")
        weighted = replay.setting_changes(*labels)
        control = replay.setting_changes(*labels, contact_only=True)
        show_change("weighted", weighted)
        show_change("contacts", control)
        shared = (set(weighted.joined) & set(control.joined)) | (
            set(weighted.separated) & set(control.separated)
        )
        different = (set(weighted.joined) | set(weighted.separated)) & set(
            control.unchanged
        )
        print(f"{len(shared)} unanimous changes also occur with contacts alone.")
        print(f"{len(different)} occur where the contact control stays unchanged.")


if __name__ == "__main__":
    main()
