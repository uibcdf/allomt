from dataclasses import replace
from types import SimpleNamespace

import pytest

from allomt import (
    FunctionalDistances,
    ReceptorContext,
    StateResponses,
    prioritize_residue_matched_state_sites,
)


def _prs(receptor, sources, receiver, values, label):
    return SimpleNamespace(
        source_atoms=sources,
        receiver_atoms=(receiver,),
        raw=((1.0,),) * len(sources),
        matrix=tuple((value,) for value in values),
        normalized=True,
        n_modes=5,
        metadata={
            "type": "analytic",
            "boundary": "isolated",
            "cutoff": label,
            "spring": 1,
            "source_frame": receptor.structure_index,
            "units": "arbitrary force units",
            "node_map": {
                "atom_index": tuple(range(len(receptor.atom_groups))),
                "group_index": receptor.atom_groups,
            },
        },
    )


@pytest.fixture
def control_pair():
    preferred = ReceptorContext("preferred", "A", (*range(8), 0))
    member = ReceptorContext("member", "A", tuple(range(10, 19)), structure_index=1)
    atom_map = {atom: 8 - atom for atom in range(8)}
    sources = tuple(range(6))
    member_sources = tuple(atom_map[atom] for atom in sources)
    receiver = 6
    member_receiver = atom_map[receiver]
    member_values = (2, 4, 99, 0, 1, 2)
    return {
        "states": {
            "preferred": StateResponses(
                preferred,
                {
                    "base": _prs(
                        preferred, sources, receiver, (6, 5, 100, 101, 9, 12), "base"
                    ),
                    "wide": _prs(
                        preferred, sources, receiver, (5, 6, 102, 98, 9, 12), "wide"
                    ),
                },
            ),
            "member": StateResponses(
                member,
                {
                    label: _prs(
                        member,
                        member_sources[::-1],
                        member_receiver,
                        member_values[::-1],
                        label,
                    )
                    for label in ("wide", "base", "extra")
                },
                atom_map,
            ),
        },
        "preferred_state": "preferred",
        "sites": {
            "candidate": (0, 8),
            "partial": (0, 7),
            "isolated": (4,),
            "functional": (6,),
            "unmodeled": (7,),
        },
        "functional_atoms": (receiver,),
        "geometry": {
            "preferred": FunctionalDistances(
                preferred,
                sources,
                (receiver,),
                ((2.0,), (2.1,), (2.2,), (1.9,), (2.0,), (6.0,)),
                "analytic preferred distances",
            ),
            "member": FunctionalDistances(
                member,
                member_sources,
                (member_receiver,),
                ((3.0,), (3.1,), (3.2,), (2.9,), (4.0,), (6.0,)),
                "analytic member distances",
            ),
        },
        "distance_tolerance": 0.4,
        "get_value": lambda value, *, to_unit: value,
        "minimum_site_group_coverage": 0.5,
    }


def test_state_residue_controls_use_shared_geometry_and_paired_medians(control_pair):
    result = prioritize_residue_matched_state_sites(**control_pair)
    candidate, partial, isolated, functional, unmodeled = result.sites

    assert result.functional_receivers == {"preferred": (6,), "member": (2,)}
    assert result.nearest_distances_nm["member"][4] == 4.0
    assert result.common_configurations == ("base", "wide")
    assert result.missing_configurations == {"preferred": ("extra",), "member": ()}
    assert candidate.preferred_atoms == (0, 8)
    assert candidate.projection.state_sources == {"preferred": (0,), "member": (8,)}
    assert candidate.control_sets == {0: (1, 2, 3)}
    assert candidate.score == partial.score == 0
    assert partial.projection.coverage == 0.5
    assert result.ranks == {
        "candidate": 1,
        "partial": 1,
        "isolated": None,
        "functional": None,
        "unmodeled": None,
    }
    first, second = candidate.contrasts
    assert (first.site_change, first.control_change, first.excess_change) == (4, 1, 3)
    assert (second.site_change, second.control_change, second.excess_change) == (
        3,
        3,
        0,
    )
    assert isolated.status == "insufficient_controls"
    assert functional.status == "overlaps_functional_region"
    assert unmodeled.status == "insufficient_shared_site_groups"


def test_state_residue_controls_retain_matched_controls_with_missing_prs(control_pair):
    response = control_pair["states"]["member"].responses["base"]
    matrix = list(response.matrix)
    matrix[response.source_atoms.index(7)] = (float("nan"),)
    response.matrix = tuple(matrix)

    candidate = prioritize_residue_matched_state_sites(**control_pair).sites[0]
    assert candidate.status == "insufficient_prs_coverage"
    assert candidate.control_sets == {0: (1, 2, 3)}
    assert candidate.score is None


def test_state_residue_controls_reuse_the_intersection_with_multiple_alternatives(
    control_pair,
):
    member = control_pair["states"]["member"]
    third = replace(member.receptor, source_id="third")
    control_pair["states"]["third"] = replace(member, receptor=third)
    geometry = control_pair["geometry"]["member"]
    lengths = list(geometry.lengths)
    lengths[3] = (4.0,)
    control_pair["geometry"]["third"] = replace(
        geometry, receptor=third, lengths=lengths
    )

    candidate = prioritize_residue_matched_state_sites(
        **control_pair, minimum_controls=2
    ).sites[0]
    assert candidate.control_sets == {0: (1, 2)}
    assert tuple(row.alternative_state for row in candidate.contrasts) == (
        "member",
        "member",
        "third",
        "third",
    )
    assert candidate.score == 0.5


def test_state_residue_controls_record_missing_state_geometry_and_configurations(
    control_pair,
):
    member_geometry = control_pair["geometry"]["member"]
    control_pair["geometry"]["member"] = replace(
        member_geometry,
        source_atoms=member_geometry.source_atoms[1:],
        lengths=member_geometry.lengths[1:],
    )
    candidate = prioritize_residue_matched_state_sites(**control_pair).sites[0]
    assert candidate.status == "missing_distances"
    assert candidate.control_sets == {}

    member = control_pair["states"]["member"]
    control_pair["states"]["member"] = replace(member, responses={})
    result = prioritize_residue_matched_state_sites(**control_pair)
    assert result.common_configurations == ()
    assert all(site.status == "no_common_configurations" for site in result.sites)
    assert all(rank is None for rank in result.ranks.values())
