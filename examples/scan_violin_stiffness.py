"""Scan three villin residues on the pinned frame using a vectorized GNM."""

import argparse
from functools import partial
from pathlib import Path

import elastnetmt as enm
import molsysmt as msm
from compare_violin_communities import villin_system

import allomt


def network(system, nodes, cutoff, *, index=0, sample="frame 0"):
    """Fix every GNM setting except the spring law."""
    build = partial(
        enm.GaussianNetworkModel,
        system,
        selection=f"atom_index in {list(nodes)}",
        structure_index=index,
        cutoff=cutoff,
        pbc=False,
        engine="vectorized",
    )
    return allomt.ViolinNetwork(
        sample,
        cutoff,
        build,
        f"MolSysMT {msm.__version__}, {sample}, structure index {index}, CA, no PBC, {cutoff}, "
        f"ElastNetMT {enm.__version__}, vectorized GNM",
    )


def villin(path, *, sensitivity=False):
    """Use two primary factors or repeat with moderate and near-unit changes."""
    import networkx as nx

    system, reference = villin_system(path)
    nodes = tuple(map(int, msm.select(system, selection='atom_name=="CA"')))
    names = msm.get(system, element="atom", selection=nodes, group_name=True)
    numbers = msm.get(system, element="atom", selection=nodes, group_id=True)
    residues = {
        atom: f"{name}{number}"
        for atom, name, number in zip(nodes, names, numbers, strict=True)
    }
    # Use the sixth position of each successive 12-node segment.
    if len(nodes) != 36:
        raise ValueError("expected 36 C-alpha atoms")
    targets = tuple(reference.atom_groups[nodes[i]] for i in (5, 17, 29))
    scan = allomt.scan_violin_stiffness(
        [network(system, nodes, cutoff) for cutoff in ("7 angstrom", "8 angstrom")],
        reference=reference,
        groups=targets,
        factors=(0.8, 1.25, 0.999999, 1.000001) if sensitivity else (0.5, 2.0),
        graph_backend=nx,
    )
    return scan, residues


def show(scan, residues):
    print("Unanimous community changes across both cutoffs and both tie orders")
    print(
        "target    factor    joined  separated   outside joins  outside splits  intermittent  opposed"
    )
    for effect in scan.effects:
        whole, outside = effect.changes, effect.outside
        print(
            f"{residues[effect.atom]:7} {effect.factor:8.7g} {len(whole.joined):9} "
            f"{len(whole.separated):10} {len(outside.joined):15} {len(outside.separated):15} "
            f"{len(whole.intermittent):13} {len(whole.opposed):8}"
        )
    print(
        "Outside pairs with a unanimous change and their signed correlation differences"
    )
    for effect in scan.effects:
        for evidence in effect.correlations:
            if evidence.atoms not in effect.outside.joined + effect.outside.separated:
                continue
            a, b = evidence.atoms
            print(
                f"{residues[effect.atom]} x{effect.factor:.7g}  {evidence.setting}  "
                f"{residues[a]}–{residues[b]}  {evidence.difference:+.6f}"
            )
    print(
        "Pairs unchanged after uniform twofold scaling",
        len(scan.uniform_control.unchanged),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--villin",
        type=Path,
        required=True,
        help="MolSysMT traj_chicken_villin_HP35_solvated.h5",
    )
    parser.add_argument("--bibtex", action="store_true")
    parser.add_argument(
        "--sensitivity", action="store_true", help="Use the four follow-up factors"
    )
    args = parser.parse_args()
    if args.bibtex:
        import ackredit

        with (
            ackredit.session("violin stiffness"),
            allomt.attribution(),
            enm.attribution(),
        ):
            scan, _ = villin(args.villin, sensitivity=args.sensitivity)
            results = (
                scan,
                scan.consensus,
                *(r.comparison for r in scan.consensus.runs),
            )
            if any(r.attribution["status"] != "recorded" for r in results) or not all(
                e.provider_attribution.get("ackredit") for e in scan.evaluations
            ):
                parser.error(
                    "Incomplete recording. Check the scan and provider attribution."
                )
            print(ackredit.get_attribution().report("bibtex"))
        return

    show(*villin(args.villin, sensitivity=args.sensitivity))


if __name__ == "__main__":
    main()
