from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from allomt import ReceiverMotion, ReceptorContext, compare_site_motion


@pytest.fixture
def case():
    reference = ReceptorContext("reference", "chain A", (0, 0, 1, 2, 3, 4, 5))
    observed = ReceptorContext("observed", "chain A", (5, 3, 1, 6), structure_index=1)
    response = SimpleNamespace(
        node_atom_indices=(0, 2, 3, 4, 5),
        source_atom_indices=(0,),
        response=((1, 0, 0), (2, 0, 0), (0, 1, 0), (0, 0, 0), (0, 0, 1)),
        forces=((1, 0, 0),),
        parameters={
            "source_structure_index": 0,
            "source_atom_count": 7,
            "force_units": "normalized spring units",
            "model": {
                "type": "AnisotropicNetworkModel",
                "node_map": {
                    "atom_index": [0, 2, 3, 4, 5],
                    "group_index": [0, 1, 2, 3, 4],
                },
            },
        },
        attribution={"operation": "sample_force_response"},
    )
    options = dict(
        reference_receptor=reference,
        observed_receptor=observed,
        site_id="candidate",
        site_atoms=(1,),
        functional_atoms=(3, 5, 2, 6, 4),
        atom_map={2: 2, 3: 1, 4: 0, 5: 3},
        observed_atoms=(0, 1, 2),
        observed_displacements=object(),
        alignment="aligned analytic control",
        get_value=Mock(return_value=((1, 0, 0), (0, -1, 0), (2, 0, 0))),
    )
    return response, options


def test_site_motion_preserves_exact_atom_matches_and_signed_directions(case):
    response, options = case
    result = compare_site_motion(response, **options)

    assert result.receivers == (
        ReceiverMotion(3, 1, -1.0),
        ReceiverMotion(2, 2, 1.0),
        ReceiverMotion(4, 0, None),
    )
    assert result.signed_cosine == pytest.approx(3 / (5 * 6) ** 0.5)
    assert result.unmodeled_atoms == (6,)
    assert result.unobserved_atoms == (5,)
    assert result.site_atoms == (1,)
    assert result.source_atoms == (0,)
    assert result.forces == ((1.0, 0.0, 0.0),)
    assert result.alignment == options["alignment"]
    assert result.attribution == {"operation": "sample_force_response"}
    options["get_value"].assert_called_once_with(
        options["observed_displacements"], to_unit="nm"
    )


def test_site_motion_reports_an_empty_overlap_without_a_score(case):
    response, options = case
    options["atom_map"] = {}
    result = compare_site_motion(response, **options)
    assert result.receivers == ()
    assert result.signed_cosine is None
    assert result.unobserved_atoms == (3, 5, 2, 4)


def test_site_motion_rejects_off_site_forces_and_non_unique_receiver_map(case):
    response, options = case
    with pytest.raises(ValueError, match="sources must lie on the selected site"):
        compare_site_motion(response, **(options | {"site_atoms": (2,)}))

    options["atom_map"][3] = 2
    with pytest.raises(ValueError, match="mapped observed atoms must contain distinct"):
        compare_site_motion(response, **options)


def test_site_motion_rejects_a_force_response_from_another_frame(case):
    response, options = case
    response.parameters["source_structure_index"] = 2
    with pytest.raises(ValueError, match="match the reference frame"):
        compare_site_motion(response, **options)
