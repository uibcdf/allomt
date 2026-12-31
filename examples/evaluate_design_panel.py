"""Replay the AlloMT MVP against pinned apo and bound structures."""

import argparse
import json
import platform
import sys
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path
from statistics import fmean
from time import monotonic

# Start the optional journal before provider imports, so a terminated process
# still identifies its last entered stage. Importing this example creates no file.
_EVENT_PATH = None
_EVENT_START = monotonic()
if __name__ == "__main__":
    _event_parser = argparse.ArgumentParser(add_help=False)
    _event_parser.add_argument("--stage-events", type=Path)
    _event_args, _ = _event_parser.parse_known_args()
    _EVENT_PATH = _event_args.stage_events
    if _EVENT_PATH is not None:
        with _EVENT_PATH.open("x", encoding="utf-8"):
            pass


def _event(stage, status, **details):
    if _EVENT_PATH is not None:
        with _EVENT_PATH.open("a", encoding="utf-8") as stream:
            stream.write(
                json.dumps(
                    {
                        "stage": stage,
                        "status": status,
                        "elapsed_seconds": monotonic() - _EVENT_START,
                        **details,
                    },
                    allow_nan=False,
                )
                + "\n"
            )


_event("provider_imports", "started")
import elastnetmt as enm  # noqa: E402
import molsysmt as msm  # noqa: E402
import networkx as nx  # noqa: E402
import pyunitwizard as puw  # noqa: E402
import topomt  # noqa: E402

from allomt import (  # noqa: E402
    CommunicationModel,
    FunctionalDistances,
    ReceptorContext,
    ReferenceMapping,
    ResidueContacts,
    analyze_candidate_sites,
    evaluate_site_recovery,
    extract_distal_footprints,
    prioritize_matched_sites,
    prioritize_residue_matched_sites,
    summarize_recovery_panel,
)

_event("provider_imports", "completed")

_MANIFEST = (
    Path(__file__).resolve().parents[1] / "devguide/validation/design_panel.json"
)


def _load_structure(directory, entry):
    filename = entry.get("file", f"{entry['pdb']}.pdb")
    if Path(filename).name != filename or Path(filename).suffix not in {".pdb", ".cif"}:
        raise ValueError("structure input must name a local PDB or mmCIF file")
    path = directory / filename
    digest = sha256(path.read_bytes()).hexdigest()
    if digest != entry["sha256"]:
        raise ValueError(
            f"{entry['pdb']} has SHA-256 {digest} instead of the pinned input"
        )
    return msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)


def _atom_labels(system):
    fields = msm.get(
        system,
        element="atom",
        chain_id=True,
        group_id=True,
        group_index=True,
        group_name=True,
        group_type=True,
        atom_name=True,
        atom_type=True,
        output_type="dictionary",
    )
    keys = tuple(
        (str(chain), str(number), str(residue))
        for chain, number, residue in zip(
            fields["chain_id"], fields["group_id"], fields["group_name"], strict=True
        )
    )
    return fields, keys


def _reference_groups(
    system, fields, keys, ligand, chains, cutoff, ligand_chain=None, ligand_group_ids=()
):
    ligands = [
        i
        for i, label in enumerate(keys)
        if label[2] == ligand
        and fields["atom_type"][i] != "H"
        and (ligand_chain is None or label[0] == ligand_chain)
        and (not ligand_group_ids or label[1] in ligand_group_ids)
    ]
    if not ligands:
        raise ValueError(f"no heavy atoms found for the declared ligand {ligand}")
    protein = [
        i
        for i, label in enumerate(keys)
        if label[0] in chains
        and fields["group_type"][i] == "amino acid"
        and fields["atom_type"][i] != "H"
    ]
    (pairs,) = msm.structure.get_contacts(
        system,
        selection=ligands,
        selection_2=protein,
        structure_indices=0,
        threshold=f"{cutoff} angstrom",
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    return {keys[int(atom)] for _, atom in pairs}


def _controls(system, nodes, functional):
    lengths = msm.structure.get_distances(
        system,
        selection=nodes,
        selection_2=functional,
        structure_indices=0,
        pbc=False,
    )
    distances = puw.get_value(lengths, to_unit="nm")[0]
    excluded = set(functional)
    others = sorted(
        (fmean(row), atom)
        for atom, row in zip(nodes, distances, strict=True)
        if atom not in excluded
    )
    count = len(functional)
    if len(others) < 2 * count:
        raise ValueError("too few non-functional nodes for two equally sized controls")
    return {
        "nearest_nonfunctional": tuple(atom for _, atom in others[:count]),
        "farthest_nonfunctional": tuple(atom for _, atom in others[-count:]),
    }


def _providers(system, receptor, node_selection, nodes, receivers, protocol):
    responses, communication = {}, {}
    unavailable = {}
    node_position = {atom: i for i, atom in enumerate(nodes)}
    receiver_positions = [node_position[atom] for atom in receivers]
    mode_counts = protocol["mode_counts"]
    measure_communication = protocol.get("measure_communication", True)
    solver = protocol.get("low_mode_solver")
    spectral_options = {} if solver is None else {"solver": solver}
    for cutoff in protocol["cutoffs_angstrom"]:
        distance = f"{cutoff} angstrom"
        _event("enm_construction", "started", cutoff_angstrom=cutoff, nodes=len(nodes))
        model = enm.AnisotropicNetworkModel(
            system, selection=node_selection, cutoff=distance, pbc=False
        )
        _event("enm_construction", "completed")
        if tuple(model.atom_indices) != nodes:
            raise ValueError("the ENM does not preserve the prepared node order")
        if measure_communication:
            (pairs,) = msm.structure.get_contacts(
                system,
                selection=nodes,
                structure_indices=0,
                threshold=distance,
                pbc=False,
                output_type="pairs",
                output_indices="atom",
            )
        try:
            _event("mode_solution", "started", solver=solver, modes=max(mode_counts))
            if solver == "dense":
                spectrum = model.solve_modes(
                    "all", dense_memory_mib=protocol.get("dense_memory_mib", 256)
                )
            else:
                spectrum = model.get_low_modes(max(mode_counts), **spectral_options)
            _event("mode_solution", "completed")
        except (enm.DegenerateNetworkError, enm.InvalidSpectrumError) as error:
            for count in mode_counts:
                unavailable[f"{distance}, {count} modes"] = {
                    "error_type": type(error).__name__,
                    "error": str(error),
                }
            continue
        for count in mode_counts:
            label = f"{distance}, {count} modes"
            _event("perturbation_response", "started", modes=count)
            responses[label] = spectrum.perturbation_response(
                receivers=receiver_positions, n_modes=count
            )
            _event("perturbation_response", "completed")
            if measure_communication:
                communication[label] = CommunicationModel(
                    receptor,
                    nodes,
                    pairs,
                    spectrum.get_cross_correlations(n_modes=count),
                    f"MolSysMT contacts; ElastNetMT ANM; {label}; isolated boundary",
                )
    return responses, communication or None, unavailable


def _functional_distances(apo, nodes, analysis):
    if analysis.regional is None or not analysis.regional.functional.receiver_atoms:
        return None
    return _distances_for_receivers(
        apo,
        analysis.receptor,
        nodes,
        analysis.regional.functional.receiver_atoms,
        "MolSysMT C-alpha distances at the pinned apo frame; isolated boundary",
    )


def _distances_for_receivers(system, receptor, nodes, receivers, provenance):
    lengths = msm.structure.get_distances(
        system,
        selection=nodes,
        selection_2=receivers,
        structure_indices=receptor.structure_index,
        pbc=False,
    )[0]
    return FunctionalDistances(receptor, nodes, receivers, lengths, provenance)


def _compare_matched(geometry, analysis, communication, panel, matched):
    return prioritize_matched_sites(
        analysis,
        geometry=geometry,
        get_value=puw.get_value,
        distance_tolerance=matched["distance_tolerance"],
        max_size_ratio=matched["max_size_ratio"],
        minimum_controls=matched["minimum_controls"],
        communication_models=communication,
        graph_backend=nx,
        max_paths=panel["max_paths"],
        min_abs_correlation=panel["min_abs_correlation"],
    )


def _residue_priorities(responses, analysis, geometry, protocol):
    return prioritize_residue_matched_sites(
        responses,
        receptor=analysis.receptor,
        sites={site.site_id: site.atoms for site in analysis.candidates},
        functional_atoms=analysis.functional_atoms,
        geometry=geometry,
        distance_tolerance=protocol["distance_tolerance"],
        get_value=puw.get_value,
        minimum_controls=protocol["minimum_controls"],
    )


def _get_footprints(apo, heavy_atoms, analysis, protocol):
    threshold = protocol["contact_threshold"]
    (atom_pairs,) = msm.structure.get_contacts(
        apo,
        selection=heavy_atoms,
        structure_indices=0,
        threshold=threshold,
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    groups = analysis.receptor.atom_groups
    contacts = {
        tuple(sorted((groups[first], groups[second])))
        for first, second in atom_pairs
        if groups[first] != groups[second]
    }
    return extract_distal_footprints(
        ResidueContacts(
            analysis.receptor,
            tuple(sorted({groups[atom] for atom in heavy_atoms})),
            tuple(sorted(contacts)),
            f"MolSysMT heavy-atom contacts at {threshold}; isolated apo frame",
        ),
        sites={site.site_id: site.atoms for site in analysis.candidates},
        functional_atoms=analysis.functional_atoms,
        graph_backend=nx,
        minimum_groups=protocol["minimum_groups"],
    )


def _assess_footprints(
    footprints, responses, controls, references, panel, geometry, residue_protocol
):
    analysis = analyze_candidate_sites(
        responses,
        receptor=footprints.receptor,
        sites=footprints.sites,
        functional_atoms=footprints.functional_atoms,
        control_regions=controls,
    )
    residue = None
    if residue_protocol is not None:
        residue = _residue_priorities(responses, analysis, geometry, residue_protocol)
    recovery = evaluate_site_recovery(
        analysis,
        references,
        top_k=panel["top_k"],
        min_reference_coverage=panel["min_reference_coverage"],
        min_jaccard=panel["min_jaccard"],
        additional_rankings=residue.ranks if residue is not None else None,
    )
    result = {
        "projection": asdict(footprints),
        "scores": analysis.scores,
        "recovery": asdict(recovery),
    }
    if residue is not None:
        result["residue_matched_priorities"] = asdict(residue)
    return result


def _run_case(
    case,
    protocol,
    directory,
    matched_protocol=None,
    residue_protocol=None,
    footprint_protocol=None,
):
    _event("load_apo", "started", case=case["id"])
    apo = _load_structure(directory, case["apo"])
    _event("load_apo", "completed")
    _event("load_bound", "started")
    bound = _load_structure(directory, case["bound"])
    _event("load_bound", "completed")
    _event("reference_mapping", "started")
    atom_fields, keys = _atom_labels(apo)
    bound_fields, bound_keys = _atom_labels(bound)
    cutoff = protocol["reference_contact_angstrom"]
    chains = case["chains"]
    observed = _reference_groups(
        bound,
        bound_fields,
        bound_keys,
        case["ligand"],
        case.get("bound_chains", chains),
        cutoff,
        case.get("ligand_chain"),
        case.get("ligand_group_ids", ()),
    )
    frozen_reference = {tuple(group) for group in case["reference_groups"]}
    if observed != frozen_reference:
        raise ValueError(
            "the contact readback differs from the frozen experimental reference"
        )
    declared_function = tuple(tuple(group) for group in case["functional_groups"])
    if "functional_ligand" in case:
        functional_system, functional_fields, functional_keys = (
            bound,
            bound_fields,
            bound_keys,
        )
        if "functional_structure" in case:
            functional_system = _load_structure(directory, case["functional_structure"])
            functional_fields, functional_keys = _atom_labels(functional_system)
        observed_function = _reference_groups(
            functional_system,
            functional_fields,
            functional_keys,
            case["functional_ligand"],
            chains,
            cutoff,
            ligand_group_ids=case.get("functional_ligand_group_ids", ()),
        )
        if observed_function != set(declared_function):
            raise ValueError(
                "the ligand contact readback differs from the frozen functional region"
            )

    groups = atom_fields["group_index"]
    protein = tuple(
        i
        for i, key in enumerate(keys)
        if key[0] in chains and atom_fields["group_type"][i] == "amino acid"
    )
    group_ids = {}
    for i in protein:
        if group_ids.setdefault(keys[i], int(groups[i])) != groups[i]:
            raise ValueError(
                "a deposited residue identity matches more than one prepared group"
            )
    nodes = tuple(i for i in protein if atom_fields["atom_name"][i] == "CA")
    node_by_key = {keys[i]: i for i in nodes}
    if len(node_by_key) != len(nodes):
        raise ValueError(
            "a deposited residue identity has more than one representative atom"
        )

    references = []
    for label, chain_map in case["chain_maps"].items():
        keys_on_apo = {
            (chain_map[chain], number, name) for chain, number, name in frozen_reference
        }
        references.append(
            ReferenceMapping(
                label,
                case["reference_source"],
                len(frozen_reference),
                tuple(
                    sorted(group_ids[key] for key in keys_on_apo if key in group_ids)
                ),
            )
        )
    functional = tuple(
        node_by_key[key] for key in declared_function if key in node_by_key
    )
    if not functional:
        raise ValueError("the declared functional region has no mapped C-alpha atoms")
    controls = _controls(apo, nodes, functional)
    chain_query = " or ".join(f"chain_id == {json.dumps(chain)}" for chain in chains)
    protein_selection = f'group_type == "amino acid" and ({chain_query})'
    _event("reference_mapping", "completed")
    _event(
        "pocket_detection",
        "started",
        detector=protocol["detector"],
        implementation=protocol["implementation"],
    )
    topography = topomt.get_topography(
        apo,
        selection=protein_selection,
        structure_index=0,
        method=protocol["detector"],
        implementation=protocol["implementation"],
    )
    _event("pocket_detection", "completed", pockets=len(topography))
    receptor = ReceptorContext(case["apo"]["sha256"], "+".join(chains), tuple(groups))
    responses, communication, unavailable = {}, None, {}
    if len(topography) and protocol.get("measure_mechanics", True):
        receivers = sorted(set(functional).union(*controls.values()))
        responses, communication, unavailable = _providers(
            apo,
            receptor,
            f'atom_name == "CA" and ({protein_selection})',
            nodes,
            receivers,
            protocol,
        )
    candidate_atoms = {
        label: pocket.atom_indices for label, pocket in topography.items()
    }
    _event("site_scoring", "started")
    analysis = analyze_candidate_sites(
        responses,
        receptor=receptor,
        sites=candidate_atoms,
        geometry_scores={label: pocket.score for label, pocket in topography.items()},
        functional_atoms=functional,
        control_regions=controls,
        communication_models=communication,
        graph_backend=nx,
        max_paths=protocol["max_paths"],
        min_abs_correlation=protocol["min_abs_correlation"],
    )
    geometry = None
    if matched_protocol is not None or residue_protocol is not None:
        geometry = _functional_distances(apo, nodes, analysis)
    matched = residue_matched = None
    additional_rankings = {}
    if matched_protocol is not None:
        matched = _compare_matched(
            geometry, analysis, communication, protocol, matched_protocol
        )
        additional_rankings.update(matched.ranks)
    if residue_protocol is not None:
        residue_matched = _residue_priorities(
            responses, analysis, geometry, residue_protocol
        )
        additional_rankings.update(residue_matched.ranks)
    recovery = evaluate_site_recovery(
        analysis,
        references,
        top_k=protocol["top_k"],
        min_reference_coverage=protocol["min_reference_coverage"],
        min_jaccard=protocol["min_jaccard"],
        additional_rankings=additional_rankings or None,
    )
    result = {
        "status": "evaluated",
        "functional_assay_evidence": "unavailable",
        "unavailable_configurations": unavailable,
        "functional_groups_without_ca": [
            key for key in declared_function if key not in node_by_key
        ],
        "reference_coverage": {
            reference.label: reference.coverage for reference in recovery.references
        },
        "analysis": asdict(analysis),
        "recovery": asdict(recovery),
    }
    if matched is not None:
        result["distal_priorities"] = asdict(matched)
    if residue_matched is not None:
        result["residue_matched_priorities"] = asdict(residue_matched)
    if footprint_protocol is not None:
        heavy_atoms = tuple(
            atom for atom in protein if atom_fields["atom_type"][atom] != "H"
        )
        footprints = _get_footprints(apo, heavy_atoms, analysis, footprint_protocol)
        result["distal_footprints"] = _assess_footprints(
            footprints,
            responses,
            controls,
            references,
            protocol,
            geometry,
            residue_protocol,
        )
    _event("site_scoring", "completed")
    return result, recovery


def main(
    structures,
    output,
    manifest_path,
    matched_path=None,
    *,
    residue_path=None,
    footprint_path=None,
    summarize=False,
    baseline=None,
    case_id=None,
):
    if output.exists():
        raise FileExistsError(output)
    manifest_bytes = manifest_path.read_bytes()
    manifest = json.loads(manifest_bytes)
    if manifest["schema"] != 1:
        raise ValueError("unsupported design panel schema")
    matched = None
    manifest_hash = sha256(manifest_bytes).hexdigest()
    if matched_path is not None:
        matched_bytes = matched_path.read_bytes()
        matched = json.loads(matched_bytes)
        if matched["schema"] != 1 or matched["base_panel_sha256"] != manifest_hash:
            raise ValueError(
                "the matched-control protocol must identify the pinned panel"
            )
    residue = None
    if residue_path is not None:
        residue_bytes = residue_path.read_bytes()
        residue = json.loads(residue_bytes)
        if residue["schema"] != 1 or manifest_hash not in residue["panel_sha256s"]:
            raise ValueError(
                "the residue-matched protocol must identify the pinned panel"
            )
    footprint = None
    if footprint_path is not None:
        footprint_bytes = footprint_path.read_bytes()
        footprint = json.loads(footprint_bytes)
        if footprint["schema"] != 1 or manifest_hash not in footprint["panel_sha256s"]:
            raise ValueError("the footprint protocol must identify the pinned panel")
    if baseline is not None and not summarize:
        raise ValueError("a comparison baseline requires --summarize")
    if summarize:
        methods = ("geometry", "functional_prs", "control_contrast")
        if matched is not None:
            methods += ("distal_functional_prs", "matched_pocket_contrast")
        if residue is not None:
            methods += ("residue_matched_contrast",)
        baseline = "geometry" if baseline is None else baseline
        if baseline not in methods:
            raise ValueError("the comparison baseline must be an enabled ranking")
    results = []
    recoveries = {}
    case_ids = [case["id"] for case in manifest["cases"]]
    if not case_ids or len(set(case_ids)) != len(case_ids):
        raise ValueError("the panel must contain distinct case IDs")
    if case_id is not None and case_id not in case_ids:
        raise ValueError(f"unknown panel case {case_id}")
    failed = False
    for case in manifest["cases"]:
        if case_id is not None and case["id"] != case_id:
            continue
        try:
            result, recovery = _run_case(
                case, manifest["protocol"], structures, matched, residue, footprint
            )
            encoded = json.dumps(result, allow_nan=False)
            print(f"{case['id']} evaluated", file=sys.stderr)
        except Exception as error:
            _event(
                "case",
                "failed",
                case=case["id"],
                error_type=type(error).__name__,
                error=str(error),
            )
            recovery = None
            failed = True
            encoded = json.dumps(
                {
                    "status": "failed",
                    "error_type": type(error).__name__,
                    "error": str(error),
                }
            )
            print(f"{case['id']} failed with {type(error).__name__}", file=sys.stderr)
        results.append({"case": case, **json.loads(encoded)})
        recoveries[case["id"]] = recovery
    report = {
        "schema": 1,
        "manifest_sha256": manifest_hash,
        "protocol": manifest["protocol"],
        "runtime": {
            "python": platform.python_version(),
            **{
                module.__name__: module.__version__
                for module in (enm, msm, nx, puw, topomt)
            },
        },
        "results": results,
    }
    if matched is not None:
        report["matched_controls"] = {
            "sha256": sha256(matched_bytes).hexdigest(),
            "protocol": matched,
        }
    if residue is not None:
        report["residue_controls"] = {
            "sha256": sha256(residue_bytes).hexdigest(),
            "protocol": residue,
        }
    if footprint is not None:
        report["footprint_protocol"] = {
            "sha256": sha256(footprint_bytes).hexdigest(),
            "protocol": footprint,
        }
    if summarize:
        report["panel_summary"] = asdict(
            summarize_recovery_panel(
                recoveries,
                methods=methods,
                baseline=baseline,
                top_k=manifest["protocol"]["top_k"],
            )
        )
    with output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    return int(failed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stage-events",
        type=Path,
        help="new JSONL path recording completed and unfinished stages",
    )
    parser.add_argument(
        "--residue-protocol",
        type=Path,
        help="optional pinned distance-matched residue protocol",
    )
    parser.add_argument(
        "--footprint-protocol",
        type=Path,
        help="optional pinned contact-connected distal footprint protocol",
    )
    parser.add_argument(
        "--structures",
        required=True,
        type=Path,
        help="directory containing the pinned PDB and mmCIF files",
    )
    parser.add_argument(
        "--output", required=True, type=Path, help="new JSON report path"
    )
    parser.add_argument("--manifest", default=_MANIFEST, type=Path)
    parser.add_argument("--case", help="run one named case in the pinned panel")
    parser.add_argument(
        "--bibtex", type=Path, help="save the executed method bibliography"
    )
    parser.add_argument(
        "--matched-protocol",
        type=Path,
        help="optional pinned matched-pocket protocol",
    )
    parser.add_argument(
        "--summarize",
        action="store_true",
        help="include coverage and paired rank summaries",
    )
    parser.add_argument(
        "--baseline",
        help="enabled ranking for paired comparisons with --summarize (default: geometry)",
    )
    args = parser.parse_args()

    def evaluate():
        return main(
            args.structures,
            args.output,
            args.manifest,
            args.matched_protocol,
            residue_path=args.residue_protocol,
            footprint_path=args.footprint_protocol,
            summarize=args.summarize,
            baseline=args.baseline,
            case_id=args.case,
        )

    if args.bibtex:
        import ackredit

        import allomt

        with (
            ackredit.session("Allosteric site recovery"),
            allomt.attribution(),
            enm.attribution(),
        ):
            status = evaluate()
            args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    else:
        status = evaluate()
    raise SystemExit(status)
