"""Verify a mapped mechanical-response and receptor-feature handoff."""

import elastnetmt as enm
import molsysmt as msm
import numpy as np
from pharmacophoremt import pyunitwizard as puw
from pharmacophoremt.modeler import from_receptor_features, get_features
from pharmacophoremt.screening import PoseEvaluator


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
    coupling = response.dci(functional_atoms=site_atoms)
    assert np.isfinite(coupling).all()

    inventory = get_features(system, selection=site_atoms, features=["aromatic ring"])
    assert len(inventory["features"]) == 1
    assert set(inventory["features"][0]["atom_indices"]) == set(site_atoms)
    generation = from_receptor_features(
        inventory,
        receptor_profile="donor_aromatic_faces",
        donor_distances=["2.8 angstrom"],
        aromatic_distances=["3.5 angstrom"],
        radius="1 angstrom",
        max_hypotheses=2,
    )
    assert len(generation["models"]) == 2
    assert generation["complete"]
    translated = msm.structure.translate(
        system,
        translation=puw.quantity([[[0.0, 0.0, 0.35]]], "nm"),
        in_place=False,
    )
    translated_statuses = []
    for query in generation["models"]:
        assert query.n_interaction_sites == 1
        assert set(query.interaction_sites[0].metadata["atom_indices"]) == set(
            site_atoms
        )
        evaluator = PoseEvaluator(query)
        assert evaluator.evaluate(system)["status"] == "not_matched"
        translated_statuses.append(evaluator.evaluate(translated)["status"])
    assert sorted(translated_statuses) == ["matched", "not_matched"]

    print(
        "Verified the mapped site handoff, two complementary hypotheses and pose matching."
    )


if __name__ == "__main__":
    main()
