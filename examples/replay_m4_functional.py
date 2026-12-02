"""Replay a matched M4 assay alongside evidence from two deposited structures."""

import argparse
import json
import platform
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from statistics import fmean

import elastnetmt as enm
import molsysmt as msm
import networkx as nx
from evaluate_design_panel import _atom_labels, _load_structure, _reference_groups

import allomt
from allomt import (
    CommunicationModel,
    FunctionalAssay,
    FunctionalReadout,
    FunctionalVariant,
    ReceptorContext,
    ResidueIdentity,
    ResidueSubstitution,
    assess_functional_modulation,
    compare_communication_routes,
    compare_mutation_modulation,
    compare_site_states,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/m4_functional_protocol.json"
)


def _assess(protocol, name, missing_arm=None):
    entry = protocol["assays"][name]
    assay = FunctionalAssay(
        target=entry["target"],
        endpoint=entry["endpoint"],
        probe=protocol["probe"],
        intervention=protocol["intervention"],
        conditions=entry["conditions"],
        unit=entry["unit"],
        site_id=protocol["structures"]["site_id"],
    )
    readouts = {
        arm: FunctionalReadout(
            row["mean"],
            assay.unit,
            f"{entry['workbook']} | {entry['sheet']} | {row['cells'][0]} (mean)",
        )
        for arm, row in entry["arms"].items()
    }
    if missing_arm is not None:
        readouts[missing_arm] = None
    return assess_functional_modulation(
        assay, neutral_margin=protocol["neutral_margin"], **readouts
    )


def _variant_control(protocol):
    control = protocol["variant_control"]
    reference = _assess(protocol, control["reference"])
    variant = _assess(protocol, control["variant"])
    if reference.assay.unit == variant.assay.unit:
        raise ValueError("the normalization control requires different assay units")
    construct = reference.assay.target
    substitution = ResidueSubstitution(
        ResidueIdentity(**control["residue"]), control["replacement"]
    )
    try:
        compare_mutation_modulation(
            FunctionalVariant(construct, reference),
            FunctionalVariant(construct, variant, (substitution,)),
            neutral_margin=protocol["neutral_margin"],
        )
    except ValueError as error:
        diagnostic = str(error)
        if diagnostic != (
            "variants require the same endpoint, probe, intervention, conditions, "
            "unit and site"
        ):
            raise
        return {
            "reference_unit": reference.assay.unit,
            "variant_unit": variant.assay.unit,
            "substitution": asdict(substitution),
            "status": "incompatible_normalization",
            "diagnostic": diagnostic,
        }
    raise RuntimeError("variant comparison accepted different normalizations")


def _alpha_carbons(fields, keys, chain):
    atoms = {}
    for atom, key in enumerate(keys):
        if (
            key[0] == chain
            and fields["group_type"][atom] == "amino acid"
            and fields["atom_name"][atom] == "CA"
        ):
            if key in atoms:
                raise ValueError(f"ambiguous C-alpha identity {key}")
            atoms[key] = atom
    return atoms


def _interface_groups(system, fields, keys, receptor_chain, transducer_chain, cutoff):
    chains = {
        chain: [
            atom
            for atom, key in enumerate(keys)
            if key[0] == chain
            and fields["group_type"][atom] == "amino acid"
            and fields["atom_type"][atom] != "H"
        ]
        for chain in (receptor_chain, transducer_chain)
    }
    if not all(chains.values()):
        raise ValueError("expected heavy atoms on M4 and Gαi1 chains")
    (pairs,) = msm.structure.get_contacts(
        system,
        selection=chains[receptor_chain],
        selection_2=chains[transducer_chain],
        structure_indices=0,
        threshold=f"{cutoff} angstrom",
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    return {keys[atom] for atom, _ in pairs}


def _model_evidence(system, receptor, aligned_atoms, receivers, cutoff):
    model = enm.GaussianNetworkModel(
        system,
        selection=f"atom_index in {list(aligned_atoms)}",
        cutoff=cutoff,
        pbc=False,
    )
    if set(model.atom_indices) != aligned_atoms.keys():
        raise ValueError("the GNM must use exactly the shared C-alpha atoms")
    positions = {atom: position for position, atom in enumerate(model.atom_indices)}
    response = model.perturbation_response(
        receivers=[positions[atom] for atom in receivers], n_modes="all"
    )
    (contacts,) = msm.structure.get_contacts(
        system,
        selection=model.atom_indices,
        structure_indices=0,
        threshold=cutoff,
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    graph = CommunicationModel(
        receptor,
        model.atom_indices,
        contacts,
        model.get_cross_correlations(n_modes="all"),
        f"MolSysMT contacts and ElastNetMT GNM. {cutoff}, all modes, isolated receptor.",
        reference_atoms=tuple(aligned_atoms[atom] for atom in model.atom_indices),
    )
    return response, graph


def _mechanical_evidence(structures, settings):
    reference, member = (settings[label] for label in ("reference", "member"))
    first, second = (_load_structure(structures, row) for row in (reference, member))
    first_fields, first_labels = _atom_labels(first)
    second_fields, second_labels = _atom_labels(second)
    chain = settings["receptor_chain"]
    first_ca = _alpha_carbons(first_fields, first_labels, chain)
    second_ca = _alpha_carbons(second_fields, second_labels, chain)
    atom_map = {
        atom: second_ca[label] for label, atom in first_ca.items() if label in second_ca
    }
    contact_cutoff = settings["heavy_contact_cutoff_angstrom"]
    ligand = settings["ligand"]
    footprint = _reference_groups(
        second,
        second_fields,
        second_labels,
        ligand["name"],
        (chain,),
        contact_cutoff,
        ligand_chain=ligand["chain"],
        ligand_group_ids=(ligand["group_id"],),
    )
    interface = _interface_groups(
        first,
        first_fields,
        first_labels,
        chain,
        settings["g_alpha_i1_chain"],
        contact_cutoff,
    )
    site_atoms = tuple(atom for atom in atom_map if first_labels[atom] in footprint)
    receivers = tuple(atom for atom in atom_map if first_labels[atom] in interface)
    if not site_atoms or not receivers:
        raise ValueError(
            "the structures must share site and Gαi1-interface C-alpha atoms"
        )
    ref_context, member_context = (
        ReceptorContext(
            row["sha256"],
            chain,
            tuple(fields["group_index"]),
            chemical_state=row["pdb"],
        )
        for row, fields in ((reference, first_fields), (member, second_fields))
    )
    ref_to_self = {atom: atom for atom in atom_map}
    member_to_ref = {atom: ref_atom for ref_atom, atom in atom_map.items()}
    member_receivers = tuple(atom_map[atom] for atom in receivers)
    by_cutoff, graphs = {}, {}
    for distance in settings["gnm_cutoffs_angstrom"]:
        cutoff = f"{distance} angstrom"
        try:
            ref_response, ref_graph = _model_evidence(
                first,
                ref_context,
                ref_to_self,
                receivers,
                cutoff,
            )
            member_response, member_graph = _model_evidence(
                second,
                member_context,
                member_to_ref,
                member_receivers,
                cutoff,
            )
        except (enm.DegenerateNetworkError, enm.InvalidSpectrumError) as error:
            by_cutoff[cutoff] = {"unavailable": str(error)}
            continue
        comparison = compare_site_states(
            ref_response,
            member_response,
            reference_receptor=ref_context,
            member_receptor=member_context,
            site_id=settings["site_id"],
            site_atoms=site_atoms,
            functional_atoms=receivers,
            atom_map=atom_map,
            summarize=enm.summarize_prs_robustness,
        )
        means = {}
        for state in (comparison.reference, comparison.member):
            finite_means = [
                row.mean_normalized_prs
                for row in state.sites[0].receivers
                if row.mean_normalized_prs is not None
            ]
            means[state.receptor.chemical_state] = (
                fmean(finite_means) if finite_means else None
            )
        by_cutoff[cutoff] = {
            "positive_modes": comparison.reference.n_modes,
            "receiver_mean_normalized_prs": means,
            "member_minus_reference_normalized_prs": [
                {
                    "residue": first_labels[row.reference_atom],
                    "value": row.normalized_prs_change,
                }
                for row in comparison.changes
            ],
        }
        for graph in (ref_graph, member_graph):
            graphs[f"{graph.receptor.chemical_state}, {cutoff}"] = graph

    routes = None
    if graphs:
        communication = compare_communication_routes(
            graphs,
            reference=ref_context,
            site_id=settings["site_id"],
            site_atoms=site_atoms,
            functional_atoms=receivers,
            graph_backend=nx,
            max_paths=settings["max_paths"],
            min_abs_correlation=settings["min_abs_correlation"],
        )
        routes = {
            "retained_paths": {
                config.label: len(config.paths)
                for config in communication.configurations
            },
            "leading_routes": [
                {
                    "residues": [first_labels[atom] for atom in route.atoms],
                    "evidence": {
                        row.configuration: {
                            "rank": row.rank,
                            "cost": row.cost,
                            "excluded_steps": [
                                {
                                    "residues": [
                                        first_labels[atom] for atom in step.atoms
                                    ],
                                    "reason": step.status,
                                }
                                for step in row.steps
                                if step.cost is None
                            ],
                        }
                        for row in route.evidence
                    },
                }
                for route in communication.routes
                if any(row.rank == 1 for row in route.evidence)
            ],
        }
    shared = {first_labels[atom] for atom in atom_map}
    return {
        "site_id": settings["site_id"],
        "reference": reference["pdb"],
        "member": member["pdb"],
        "shared_ca_count": len(atom_map),
        "site_residues": [first_labels[atom] for atom in site_atoms],
        "unmapped_site_residues": sorted(footprint - shared),
        "receiver_residues": [first_labels[atom] for atom in receivers],
        "unmapped_receiver_residues": sorted(interface - shared),
        "gnm": by_cutoff,
        "communication": routes,
    }


def main(structures: Path, output: Path, protocol_path: Path = _PROTOCOL):
    """Write a report with separate functional and structure-based evidence."""
    if output.exists():
        raise FileExistsError(output)
    protocol_bytes = protocol_path.read_bytes()
    protocol = json.loads(protocol_bytes)
    primary = _assess(protocol, "wt_trupath")
    incomplete = _assess(protocol, "wt_trupath", missing_arm="intervention_only")
    report = {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "publication": protocol["publication"],
        "protocol_sha256": sha256(protocol_bytes).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "python": platform.python_version(),
        "runtime": {
            module.__name__: {
                "version": version(module.__name__),
                "origin": str(Path(module.__file__).resolve()),
            }
            for module in (allomt, enm, msm, nx)
        },
        "functional": asdict(primary),
        "missing_intervention_only_control": {
            "direction": incomplete.direction,
            "modulation": incomplete.modulation,
            "probe_effect": asdict(incomplete.probe_effect),
        },
        "variant_normalization_control": _variant_control(protocol),
        "mechanical_evidence": _mechanical_evidence(structures, protocol["structures"]),
    }
    with output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "structures", type=Path, help="directory with pinned mmCIF inputs"
    )
    parser.add_argument(
        "output", type=Path, help="path for the new JSON evidence report"
    )
    parser.add_argument("--protocol", type=Path, default=_PROTOCOL)
    args = parser.parse_args()
    main(args.structures, args.output, args.protocol)
