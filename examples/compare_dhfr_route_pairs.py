"""Challenge fixed DHFR communication hypotheses with two intermediate masks."""

import argparse
import hashlib
import importlib.util
import json
import subprocess
from dataclasses import asdict, replace
from math import exp
from pathlib import Path

from screen_dhfr_communication import DIGEST, _prepare, credit_screen

import allomt as allo


def provider_snapshot():
    """Retain actual source bytes while the shared provider is under development."""
    package = Path(importlib.util.find_spec("elastnetmt").origin).resolve().parent
    return {
        "root": str(package),
        "head": subprocess.check_output(
            ["git", "-C", str(package), "rev-parse", "HEAD"], text=True
        ).strip(),
        "worktree": subprocess.check_output(
            ["git", "-C", str(package), "status", "--short"], text=True
        ).splitlines(),
        "python_sources": {
            str(p.relative_to(package)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(package.rglob("*.py"))
        },
    }


def run(path, ackredit, *, uniform_contact_control=False):
    import elastnetmt as enm
    import molsysmt as msm
    import networkx as nx

    system, atoms, groups = _prepare(path, msm)
    node_atoms = tuple(atoms.values())
    reference = allo.ReceptorContext(
        f"1RX2 sha256 {DIGEST}", "chain A, frame 0", groups
    )
    results, provider, reports = [], [], []
    # Previously nominated disagreements; observed pair outcomes are unavailable.
    pairs = ((7, 14), (24, 25))
    for cutoff in (8, 7, 9):
        network = enm.GaussianNetworkModel(
            system,
            selection=f"atom_index in {list(node_atoms)}",
            cutoff=f"{cutoff} angstrom",
            pbc=False,
            engine="vectorized",
        )
        if tuple(network.atom_indices) != node_atoms:
            raise ValueError("provider node axis differs from the mapped C-alpha axis")
        (contacts,) = msm.structure.get_contacts(
            system,
            selection=node_atoms,
            structure_indices=0,
            threshold=f"{cutoff} angstrom",
            pbc=False,
            output_type="pairs",
            output_indices="atom",
        )
        correlations = network.get_cross_correlations(n_modes="all")
        provider.append(network.last_attribution)
        model = allo.CommunicationModel(
            reference,
            node_atoms,
            tuple(map(tuple, contacts)),
            correlations,
            f"GNM all positive modes; {cutoff} angstrom C-alpha contacts; no PBC",
        )
        for source in (121, 120):
            for first, second in pairs:
                arguments = dict(
                    reference=reference,
                    source_atom=atoms[source],
                    target_atom=atoms[27],
                    first_atom=atoms[first],
                    second_atom=atoms[second],
                    graph_backend=nx,
                )
                result = allo.assess_paired_route_masks(model, **arguments)
                results.append(result)
                numbers = {atom: n for n, atom in atoms.items()}
                reports.append(
                    {
                        "cutoff_angstrom": cutoff,
                        "source_residue": source,
                        "target_residue": 27,
                        "masked_residues": (first, second),
                        "interaction": result.relative_strength_interaction,
                        "connectivity_pattern": result.connectivity_pattern,
                        "outcomes": [
                            {
                                **asdict(o),
                                "residue_path": None
                                if o.path is None
                                else [numbers[a] for a in o.path],
                            }
                            for o in result.outcomes
                        ],
                        "attribution": result.attribution,
                    }
                )
                if uniform_contact_control:
                    # Constant -log(|r|)=1 assigns uniform cost to each eligible contact.
                    edges = tuple(
                        step.atoms
                        for step in result.contacts
                        if step.status == "eligible"
                    )
                    constant_row = (exp(-1),) * len(node_atoms)
                    control = replace(
                        model,
                        contacts=edges,
                        correlations=(constant_row,) * len(node_atoms),
                        provenance="Uniform unit path cost on the exact eligible GNM contact graph",
                    )
                    unweighted = allo.assess_paired_route_masks(control, **arguments)
                    results.append(unweighted)
                    if tuple(o.connected for o in result.outcomes) != tuple(
                        o.connected for o in unweighted.outcomes
                    ):
                        raise RuntimeError(
                            "weighted and unit-cost graphs differ in connectivity"
                        )
                    reports[-1]["uniform_contact_control"] = {
                        "contacts": len(edges),
                        "interaction": unweighted.relative_strength_interaction,
                        "outcomes": [asdict(o) for o in unweighted.outcomes],
                        "attribution": unweighted.attribution,
                    }
    credit_screen(ackredit, results, provider)
    return {
        "source_sha256": DIGEST,
        "nodes": len(atoms),
        "cases": reports,
        "provider_attribution": provider,
        "limitations": "Fixed GNM contact-correlation graphs, not simulated deletions or measured double mutants. Previously nominated residues, cutoffs and insertion flanks are sensitivity choices. No functional sign, graph-relaxation, causal-path or new blind-validation claim.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--structure", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path, required=True)
    parser.add_argument("--uniform-contact-control", action="store_true")
    args = parser.parse_args()
    before = provider_snapshot()
    import ackredit
    import elastnetmt

    with (
        ackredit.session("DHFR paired route masks"),
        allo.attribution(),
        elastnetmt.attribution(),
    ):
        result = run(
            args.structure,
            ackredit,
            uniform_contact_control=args.uniform_contact_control,
        )
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    after = provider_snapshot()
    if before["python_sources"] != after["python_sources"]:
        raise RuntimeError(
            "ElastNetMT source changed during the replay; retain no qualified result"
        )
    result["provider_source_before"] = before
    result["provider_source_after"] = after
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
