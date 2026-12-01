"""Replay state selectivity on a fixed pocket cohort and two deposited states."""

import argparse
import json
from collections import Counter
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

import elastnetmt as enm
import molsysmt as msm
import pyunitwizard as puw
import topomt
from evaluate_design_panel import (
    _atom_labels,
    _controls,
    _distances_for_receivers,
    _get_footprints,
    _load_structure,
)

from allomt import (
    CommunicationModel,
    ReceptorContext,
    ResidueIdentity,
    StateDesignObjective,
    StateResponses,
    analyze_candidate_sites,
    explain_state_design_site,
    map_mutation_hypothesis,
    prioritize_residue_matched_state_sites,
    prioritize_state_design_sites,
    prioritize_state_selective_sites,
)

_MANIFEST = (
    Path(__file__).resolve().parents[1] / "devguide/validation/design_panel.json"
)


def _protein_atoms(system, chains):
    fields, keys = _atom_labels(system)
    atoms = {
        atom: (*key, fields["atom_name"][atom])
        for atom, key in enumerate(keys)
        if key[0] in chains and fields["group_type"][atom] == "amino acid"
    }
    return fields, atoms


def _atom_correspondence(preferred, alternative):
    counts = Counter(preferred.values())
    target_counts = Counter(alternative.values())
    lookup = {key: atom for atom, key in alternative.items() if target_counts[key] == 1}
    return {
        atom: lookup[key]
        for atom, key in preferred.items()
        if counts[key] == 1 and key in lookup
    }


def _responses(system, nodes, receivers, protocol, *, communication_receptor=None):
    selection = f"atom_index in {list(nodes)}"
    responses, missing, communication = {}, {}, {}
    for cutoff in protocol["cutoffs_angstrom"]:
        distance = f"{cutoff} angstrom"
        model = enm.AnisotropicNetworkModel(
            system, selection=selection, cutoff=distance, pbc=False
        )
        if set(model.atom_indices) != set(nodes):
            raise ValueError("the model must use the shared C-alpha population")
        indices = {atom: position for position, atom in enumerate(model.atom_indices)}
        receiver_positions = [indices[atom] for atom in receivers]
        counts = protocol["mode_counts"]
        try:
            spectrum = model.get_low_modes(max(counts))
        except (enm.DegenerateNetworkError, enm.InvalidSpectrumError) as error:
            for count in counts:
                missing[f"{distance}, {count} modes"] = str(error)
            continue
        if communication_receptor is not None:
            (contacts,) = msm.structure.get_contacts(
                system,
                selection=model.atom_indices,
                structure_indices=communication_receptor.structure_index,
                threshold=distance,
                pbc=False,
                output_type="pairs",
                output_indices="atom",
            )
        for count in counts:
            label = f"{distance}, {count} modes"
            responses[label] = spectrum.perturbation_response(
                receivers=receiver_positions, n_modes=count
            )
            if communication_receptor is not None:
                communication[label] = CommunicationModel(
                    communication_receptor,
                    tuple(model.atom_indices),
                    contacts,
                    spectrum.get_cross_correlations(n_modes=count),
                    f"MolSysMT contact map; ElastNetMT ANM; {label}; isolated boundary",
                )
    return responses, missing, communication


def _design_objectives(protocol):
    paired = {"residue_selectivity": 0.0}
    both = {**paired, "regional_selectivity": 0.0}
    all_configs = tuple(
        f"{cutoff} angstrom, {count} modes"
        for cutoff in protocol["cutoffs_angstrom"]
        for count in protocol["mode_counts"]
    )
    return {
        "positive_residue_selectivity": StateDesignObjective(
            paired, "residue_selectivity"
        ),
        "positive_by_both_comparisons": StateDesignObjective(
            both, "residue_selectivity"
        ),
        "positive_by_both_with_preferred_contrast": StateDesignObjective(
            {**both, "preferred_regional_contrast": 0.0}, "residue_selectivity"
        ),
        "positive_by_both_with_all_configurations": StateDesignObjective(
            both, "residue_selectivity", all_configs
        ),
    }


def main(
    structures,
    output,
    *,
    manifest_path=_MANIFEST,
    case_id="tctim",
    minimum_site_group_coverage=None,
    minimum_functional_group_coverage=1.0,
    residue_control_tolerance=None,
    design_shortlists=False,
    explain_sites=(),
):
    if output.exists():
        raise FileExistsError(output)
    if explain_sites and not design_shortlists:
        raise ValueError("site explanations require design shortlists")
    if design_shortlists and (
        residue_control_tolerance is None or minimum_site_group_coverage is None
    ):
        raise ValueError(
            "design shortlists require a residue control tolerance and a site coverage floor"
        )
    for name, minimum in (
        ("site", minimum_site_group_coverage),
        ("functional", minimum_functional_group_coverage),
    ):
        if minimum is not None and not 0 <= minimum <= 1:
            raise ValueError(f"minimum {name} group coverage must be in [0, 1]")
    manifest_bytes = manifest_path.read_bytes()
    manifest = json.loads(manifest_bytes)
    case = next((row for row in manifest["cases"] if row["id"] == case_id), None)
    if case is None:
        raise ValueError("the chosen case must be present in the structure manifest")
    protocol = manifest["protocol"]
    preferred, alternative = case["apo"], case["bound"]
    first = _load_structure(structures, preferred)
    second = _load_structure(structures, alternative)
    chains = case["chains"]
    first_fields, first_atoms = _protein_atoms(first, chains)
    second_fields, second_atoms = _protein_atoms(second, chains)
    atom_map = _atom_correspondence(first_atoms, second_atoms)
    nodes = tuple(atom for atom in atom_map if first_atoms[atom][-1] == "CA")
    by_group = {first_atoms[atom][:3]: atom for atom in nodes}
    groups = tuple(tuple(group) for group in case["functional_groups"])
    shared_groups = tuple(group for group in groups if group in by_group)
    missing_groups = tuple(group for group in groups if group not in by_group)
    functional_coverage = len(shared_groups) / len(groups) if groups else 0.0
    if not shared_groups or functional_coverage < minimum_functional_group_coverage:
        raise ValueError(
            f"insufficient shared C-alpha coverage for functional groups "
            f"({len(shared_groups)}/{len(groups)}). Missing {missing_groups}"
        )
    functional = tuple(by_group[group] for group in shared_groups)
    controls = _controls(first, nodes, functional)
    receivers = tuple(sorted(set(functional).union(*controls.values())))

    reference_id, alternative_id = preferred["pdb"], alternative["pdb"]
    reference = ReceptorContext(
        preferred["sha256"],
        "+".join(chains),
        tuple(first_fields["group_index"]),
        chemical_state=reference_id,
    )
    member = ReceptorContext(
        alternative["sha256"],
        "+".join(chains),
        tuple(second_fields["group_index"]),
        chemical_state=alternative_id,
    )
    chain_query = " or ".join(f"chain_id == {json.dumps(chain)}" for chain in chains)
    pockets = topomt.get_topography(
        first,
        selection=f'group_type == "amino acid" and ({chain_query})',
        structure_index=0,
        method=protocol["detector"],
        implementation=protocol["implementation"],
    )
    inventory = analyze_candidate_sites(
        {},
        receptor=reference,
        sites={label: pocket.atom_indices for label, pocket in pockets.items()},
        functional_atoms=functional,
        control_regions=controls,
    )
    footprint_protocol = {"contact_threshold": "4 angstrom", "minimum_groups": 3}
    footprint = _get_footprints(
        first,
        tuple(atom for atom in first_atoms if first_fields["atom_type"][atom] != "H"),
        inventory,
        footprint_protocol,
    )
    if set(explain_sites) - footprint.sites.keys():
        raise ValueError("site explanations must identify existing footprints")
    ref_responses, ref_missing, ref_graphs = _responses(
        first,
        nodes,
        receivers,
        protocol,
        communication_receptor=reference if explain_sites else None,
    )
    alt_nodes = tuple(atom_map[atom] for atom in nodes)
    alt_responses, alt_missing, alt_graphs = _responses(
        second,
        alt_nodes,
        tuple(atom_map[atom] for atom in receivers),
        protocol,
        communication_receptor=member if explain_sites else None,
    )
    states = {
        reference_id: StateResponses(reference, ref_responses),
        alternative_id: StateResponses(member, alt_responses, atom_map),
    }
    selection_options = {
        "preferred_state": reference_id,
        "sites": footprint.sites,
        "functional_atoms": functional,
    }
    design = matched = None
    if residue_control_tolerance is not None:
        native = {
            reference_id: (first, reference, nodes, functional),
            alternative_id: (
                second,
                member,
                alt_nodes,
                tuple(atom_map[atom] for atom in functional),
            ),
        }
        geometry = {
            label: _distances_for_receivers(
                system,
                receptor,
                tuple(sorted(source_atoms)),
                tuple(sorted(target_atoms)),
                f"MolSysMT C-alpha distances at pinned {label} frame, isolated boundary",
            )
            for label, (system, receptor, source_atoms, target_atoms) in native.items()
        }
        matched_options = {
            **selection_options,
            "geometry": geometry,
            "distance_tolerance": residue_control_tolerance,
            "get_value": puw.get_value,
            "minimum_site_group_coverage": (
                1.0
                if minimum_site_group_coverage is None
                else minimum_site_group_coverage
            ),
        }
        if design_shortlists:
            design = prioritize_state_design_sites(
                states,
                **matched_options,
                control_regions=controls,
                objectives=_design_objectives(protocol),
                record_source_contrasts=bool(explain_sites),
            )
            matched = design.residue_matched
        else:
            matched = prioritize_residue_matched_state_sites(states, **matched_options)
    result = (
        design.regional
        if design is not None
        else prioritize_state_selective_sites(
            states,
            **selection_options,
            control_regions=controls,
            minimum_site_group_coverage=minimum_site_group_coverage,
        )
    )
    report = {
        "case": case_id,
        "manifest_sha256": sha256(manifest_bytes).hexdigest(),
        "inputs": [preferred, alternative],
        "preferred_state": result.preferred_state,
        "runtime": {
            module.__name__: module.__version__ for module in (enm, msm, topomt)
        },
        "shared_nodes": len(nodes),
        "mapped_protein_atoms": len(atom_map),
        "parent_pockets": len(pockets),
        "footprint_protocol": footprint_protocol,
        "preferred_functional_atoms": functional,
        "preferred_control_regions": controls,
        "compared_configurations": result.common_configurations,
        "unavailable_configurations": {
            reference_id: ref_missing,
            alternative_id: alt_missing,
        },
        "ranks": result.ranks,
        "score_unit": result.score_unit,
        "sites": [asdict(site) for site in result.sites],
    }
    if minimum_site_group_coverage is not None:
        report["minimum_site_group_coverage"] = result.minimum_site_group_coverage
        report["site_projections"] = {
            label: asdict(projection)
            for label, projection in result.site_projections.items()
        }
    if (
        minimum_site_group_coverage is not None
        or minimum_functional_group_coverage != 1
    ):
        report["functional_group_coverage"] = {
            "minimum_coverage": minimum_functional_group_coverage,
            "coverage": functional_coverage,
            "preferred_groups": groups,
            "shared_preferred_groups": shared_groups,
            "missing_preferred_groups": missing_groups,
        }
    if matched is not None:
        matched_report = asdict(matched)
        del matched_report["source_contrasts"]
        report["residue_matched_state_priorities"] = matched_report
    if design is not None:
        report["design_evidence"] = [asdict(site) for site in design.sites]
        report["design_shortlists"] = {
            label: {
                **asdict(shortlist),
                "ranked_site_ids": tuple(shortlist.preferred_sites),
            }
            for label, shortlist in design.shortlists.items()
        }
    if explain_sites:
        import networkx as nx

        models = {reference_id: ref_graphs, alternative_id: alt_graphs}
        mechanisms = {
            label: explain_state_design_site(
                design,
                site_id=label,
                communication_models=models,
                graph_backend=nx,
                max_paths=3,
                min_abs_correlation=0.2,
            )
            for label in explain_sites
        }
        report["site_mechanisms"] = {
            label: asdict(mechanism) for label, mechanism in mechanisms.items()
        }
        report["mechanism_reference_labels"] = {
            atom: first_atoms[atom][:3] for atom in nodes
        }
        residues_by_group = {
            reference.atom_groups[atom]: ResidueIdentity(*first_atoms[atom][:3])
            for atom in nodes
        }
        report["mutation_hypotheses"] = {
            label: asdict(
                map_mutation_hypothesis(
                    mechanism,
                    reference_construct=reference_id,
                    residues_by_group=residues_by_group,
                )
            )
            for label, mechanism in mechanisms.items()
        }
    payload = json.dumps(report, indent=2, sort_keys=True, allow_nan=False)
    with output.open("x", encoding="utf-8") as stream:
        stream.write(payload + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--structures", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, default=_MANIFEST)
    parser.add_argument("--case", default="tctim")
    parser.add_argument(
        "--minimum-site-group-coverage",
        type=float,
        help="minimum fraction of original site groups with a shared modeled source",
    )
    parser.add_argument(
        "--minimum-functional-group-coverage",
        type=float,
        default=1.0,
        help="minimum fraction of declared functional groups on the shared C-alpha axis",
    )
    parser.add_argument(
        "--residue-control-tolerance",
        help="add the paired residue baseline with this distance tolerance including units",
    )
    parser.add_argument(
        "--design-shortlists",
        action="store_true",
        help="add design shortlists with explicit positive contrasts and model coverage",
    )
    parser.add_argument(
        "--explain-site",
        action="append",
        default=[],
        metavar="SITE_ID",
        help="explain a named site or comparator with fixed residue controls and graph masks",
    )
    args = parser.parse_args()
    main(
        args.structures,
        args.output,
        manifest_path=args.manifest,
        case_id=args.case,
        minimum_site_group_coverage=args.minimum_site_group_coverage,
        minimum_functional_group_coverage=args.minimum_functional_group_coverage,
        residue_control_tolerance=args.residue_control_tolerance,
        design_shortlists=args.design_shortlists,
        explain_sites=args.explain_site,
    )
