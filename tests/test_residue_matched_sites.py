from dataclasses import replace
from types import SimpleNamespace

import pytest

from allomt import (
    FunctionalDistances,
    ReceptorContext,
    prioritize_residue_matched_sites,
)

FUNCTIONAL = (9, 10)
GROUPS = (*range(11), 0)
DISTANCES = (1, 2, 1, 1.1, 1.2, 2, 2.1, 2.2, 8, 0, 0)


def _response(means, *, reverse=False, missing=()):
    sources = tuple(atom for atom in range(11) if atom not in missing)
    receivers = FUNCTIONAL
    if reverse:
        sources, receivers = sources[::-1], receivers[::-1]
    return SimpleNamespace(
        source_atoms=sources,
        receiver_atoms=receivers,
        raw=tuple((1, 1) for _ in sources),
        matrix=tuple(
            tuple(means[atom] + (1 if receiver == 9 else -1) for receiver in receivers)
            for atom in sources
        ),
        normalized=True,
        metadata={
            "source_frame": 0,
            "units": "modeled force units",
            "node_map": {"atom_index": list(range(11)), "group_index": list(range(11))},
        },
    )


@pytest.fixture
def inputs():
    receptor = ReceptorContext("analytic", "A", GROUPS)
    return (
        {
            "a": _response((9, 11, 2, 3, 4, 4, 5, 6, 9, 1, 1)),
            "b": _response((6, 8, 4, 5, 6, 6, 7, 8, 9, 1, 1), reverse=True),
        },
        {
            "receptor": receptor,
            "sites": {"signal": (11, 1), "peer": (2,), "sparse": (8,), "active": (9,)},
            "functional_atoms": FUNCTIONAL,
            "geometry": FunctionalDistances(
                receptor,
                tuple(range(11)),
                FUNCTIONAL,
                tuple((distance + 1, distance) for distance in DISTANCES),
                "analytic distances",
            ),
            "distance_tolerance": 0.25,
            "get_value": lambda value, *, to_unit: value,
        },
    )


def test_residue_baseline_retains_controls_and_compares_the_same_sources(inputs):
    responses, options = inputs
    result = prioritize_residue_matched_sites(responses, **options)
    signal, peer, sparse, active = result.pockets

    assert signal.site.atoms == (11, 1)
    assert signal.modeled_sources == (0, 1)
    assert [match.control_atoms for match in signal.controls] == [(2, 3, 4), (5, 6, 7)]
    assert [match.distance_nm for match in signal.controls] == [1, 2]
    assert [
        (row.configuration, row.functional_prs, row.expected_prs, row.excess_prs)
        for row in signal.responses
    ] == [("a", 10, 4, 6), ("b", 7, 6, 1)]
    assert (signal.score, peer.score) == (1, -2)
    assert [pocket.status for pocket in (sparse, active)] == [
        "insufficient_controls",
        "overlaps_functional_region",
    ]
    assert result.control_source_atoms == tuple(range(9))
    assert result.ranks["residue_matched_contrast"] == {
        "signal": 1,
        "peer": 2,
        "sparse": None,
        "active": None,
    }


def test_controls_require_finite_coverage_in_every_configuration(inputs):
    responses, options = inputs
    responses["b"] = _response((6, 8, 4, 5, float("nan"), 6, 7, 8, 9, 1, 1))
    result = prioritize_residue_matched_sites(responses, **options)
    signal = result.pockets[0]
    assert signal.status == "insufficient_controls"
    assert signal.score is None
    assert signal.controls[0].control_atoms == (2, 3)
    assert signal.responses == ()


def test_geometry_and_source_coverage_have_distinct_outcomes(inputs):
    responses, options = inputs
    result = prioritize_residue_matched_sites(
        responses, **(options | {"geometry": None})
    )
    assert result.pockets[0].status == "missing_distances"
    result = prioritize_residue_matched_sites({}, **options)
    assert result.pockets[0].status == "no_comparable_prs"
    responses["b"] = _response((6, 8, 4, 5, 6, 6, 7, 8, 9, 1, 1), missing=(0,))
    result = prioritize_residue_matched_sites(responses, **options)
    assert result.pockets[0].status == "different_source_atoms"


def test_residue_matching_rejects_mixed_frames_and_duplicate_source_groups(inputs):
    responses, options = inputs
    wrong_frame = replace(options["receptor"], structure_index=1)
    with pytest.raises(ValueError, match="source_frame"):
        prioritize_residue_matched_sites(
            responses, **(options | {"receptor": wrong_frame})
        )

    response = responses["a"]
    response.source_atoms += (11,)
    response.matrix += ((3, 1),)
    response.raw += ((1, 1),)
    response.metadata["node_map"]["atom_index"].append(11)
    response.metadata["node_map"]["group_index"].append(0)
    with pytest.raises(ValueError, match="one modeled source per residue"):
        prioritize_residue_matched_sites(responses, **options)
