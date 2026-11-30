"""Verify a mapped mechanical-response and receptor-feature handoff."""

from functools import partial

import elastnetmt as enm
import molsysmt as msm
import numpy as np
from pharmacophoremt import pyunitwizard as puw
from pharmacophoremt.modeler import from_receptor_features, get_features
from pharmacophoremt.screening import PoseEvaluator

from allomt import (
    ReceptorContext,
    assess_sites,
    capture_site_features,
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
    translated_statuses = []
    for query in generation.models:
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
