"""Verify a mapped mechanical-response and receptor-feature handoff."""

from functools import partial

import elastnetmt as enm
import molsysmt as msm
import numpy as np
from pharmacophoremt import pyunitwizard as puw
from pharmacophoremt.modeler import from_receptor_features, get_features
from pharmacophoremt.screening import PoseEvaluator

from allomt import (
    CandidatePose,
    ReceptorContext,
    analyze_candidate_sites,
    assess_sites,
    capture_site_features,
    evaluate_site_poses,
    generate_site_pharmacophores,
)


def main():
    """Exercise the public provider calls on a prepared eight-atom control."""
    molecule = msm.convert("smiles:CCc1ccccc1", to_form="rdkit.Mol")
    system = msm.convert(molecule, to_form="molsysmt.MolSys")
    coordinates = [
        [0.44, 0.05, 0.0],
        [0.29, 0.0, 0.0],
        [0.14, 0.0, 0.0],
        [0.07, 0.1212435565298214, 0.0],
        [-0.07, 0.1212435565298214, 0.0],
        [-0.14, 0.0, 0.0],
        [-0.07, -0.1212435565298214, 0.0],
        [0.07, -0.1212435565298214, 0.0],
    ]
    system.structures.append(coordinates=puw.quantity([coordinates], "nm"))

    site_atoms = [2, 3, 4, 5, 6, 7]
    receiver_atoms = [0, 1]
    model = enm.GaussianNetworkModel(
        system, selection="all", cutoff="6 angstrom", pbc=False
    )
    response = model.perturbation_response(receivers=receiver_atoms)
    assert response.source_atoms.tolist() == list(range(8))
    assert response.receiver_atoms.tolist() == receiver_atoms
    receptor = ReceptorContext(
        "prepared ethylbenzene control",
        "single molecule",
        tuple(msm.get(system, element="atom", group_index=True)),
    )
    assessment = assess_sites(
        response,
        receptor=receptor,
        sites={"aromatic site": site_atoms},
        functional_atoms=receiver_atoms,
        dci_baseline_sources=response.source_atoms,
    )
    (site,) = assessment.sites
    assert site.source_atoms == tuple(site_atoms)
    assert tuple(row.atom_index for row in site.receivers) == tuple(receiver_atoms)
    assert np.isfinite([row.dci for row in site.receivers]).all()

    workflow = analyze_candidate_sites(
        {"GNM": response},
        receptor=receptor,
        sites={site.site_id: site.site_atoms},
        geometry_scores={},
        functional_atoms=receiver_atoms[:1],
        control_regions={"other receiver": receiver_atoms[1:]},
    )
    assert workflow.selected.atoms == site.site_atoms
    assessment = workflow.regional.functional.configurations[0].assessment
    (site,) = assessment.sites
    capture = capture_site_features(
        system,
        assessment,
        site_id=site.site_id,
        source_id=receptor.source_id,
        capture=get_features,
        families=["aromatic ring"],
    )
    inventory = capture.inventory
    assert len(inventory["features"]) == 1
    assert set(inventory["features"][0]["atom_indices"]) == set(site_atoms)
    generate = partial(
        from_receptor_features,
        receptor_profile="donor_aromatic_faces",
        donor_distances=["2.8 angstrom"],
        aromatic_distances=["3.5 angstrom"],
        radius="1 angstrom",
    )
    first = generate_site_pharmacophores(
        capture, generate=partial(generate, max_hypotheses=1)
    )
    assert len(first.models) == 1
    assert not first.complete
    generation = generate_site_pharmacophores(
        capture, generate=partial(generate, max_hypotheses=2)
    )
    assert generation.features.site == site
    assert len(generation.models) == 2
    assert generation.complete
    translated = msm.structure.translate(
        system,
        translation=puw.quantity([[[0.0, 0.0, 0.35]]], "nm"),
        in_place=False,
    )
    for query in generation.models:
        assert query.n_interaction_sites == 1
        assert set(query.interaction_sites[0].metadata["atom_indices"]) == set(
            site_atoms
        )
    poses = [
        CandidatePose("control ligand", "unshifted", system),
        CandidatePose("control ligand", "translated", translated),
    ]
    options = dict(
        receptor_source_id=receptor.source_id,
        receptor_structure_index=receptor.structure_index,
        evaluator=PoseEvaluator,
    )
    partial_evaluation = evaluate_site_poses(first, poses, **options)
    assert len(partial_evaluation.evaluations) == 2
    assert not partial_evaluation.pharmacophores.complete
    evaluation = evaluate_site_poses(generation, poses, **options)
    assert len(evaluation.evaluations) == 4
    matches = [
        row for row in evaluation.evaluations if row.result["status"] == "matched"
    ]
    (match,) = matches
    assert match.pose_id == "translated"
    assert not match.result["missing_essential_sites"]
    (assignment,) = match.result["assignments"]
    assert set(assignment["atom_indices"]) == set(site_atoms)
    interaction = generation.models[match.hypothesis_index].interaction_sites[
        assignment["site_index"]
    ]
    assert set(interaction.metadata["atom_indices"]) == set(site_atoms)

    print(
        "Verified the mapped site handoff, two complementary hypotheses and pose matching."
    )


if __name__ == "__main__":
    main()
