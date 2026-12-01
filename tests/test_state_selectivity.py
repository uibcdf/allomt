from dataclasses import replace
from types import SimpleNamespace

import pytest

from allomt import ReceptorContext, StateResponses, prioritize_state_selective_sites

FUNCTIONAL = (3,)
CONTROLS = {"near": (4,), "far": (5,)}
IDENTITY = {atom: atom for atom in range(8)}
REVERSED = {atom: 7 - atom for atom in range(8)}


def _response(receptor, mapping, values, label, *, reverse=False):
    sources = [mapping[atom] for atom in (0, 1, 2)]
    receivers = [mapping[atom] for atom in (3, 4, 5)]
    if reverse:
        sources.reverse()
        receivers.reverse()
        values = [tuple(reversed(row)) for row in reversed(values)]
    return SimpleNamespace(
        source_atoms=sources,
        receiver_atoms=receivers,
        raw=((1, 1, 1),) * 3,
        matrix=values,
        normalized=True,
        n_modes=5,
        total_modes=12,
        metadata={
            "source_frame": receptor.structure_index,
            "type": "analytic",
            "cutoff": label,
            "boundary": "isolated",
            "spring": 1,
            "units": "arbitrary force units",
            "node_map": {
                "atom_index": list(range(8)),
                "group_index": list(receptor.atom_groups),
            },
        },
        attribution={},
    )


@pytest.fixture
def inputs():
    ref = ReceptorContext("preferred", "A", tuple(range(8)))
    member = ReceptorContext(
        "alternative A", "A", tuple(range(20, 28)), structure_index=1
    )
    third = ReceptorContext("alternative B", "A", tuple(range(40, 48)))
    preferred = StateResponses(
        ref,
        {
            "base": _response(ref, IDENTITY, ((8, 3, 2), (4, 2, 3), (4, 2, 1)), "base"),
            "soft": _response(ref, IDENTITY, ((7, 4, 2), (5, 3, 3), (4, 2, 1)), "soft"),
            "extra": _response(
                ref, IDENTITY, ((7, 4, 2), (5, 3, 3), (4, 2, 1)), "extra"
            ),
        },
    )
    alternative = StateResponses(
        member,
        {
            "soft": _response(
                member,
                REVERSED,
                ((4, 2, 2), (5, 3, 3), (4, 2, 1)),
                "soft",
                reverse=True,
            ),
            "base": _response(
                member,
                REVERSED,
                ((4, 2, 3), (6, 3, 2), (4, 2, 1)),
                "base",
                reverse=True,
            ),
        },
        {atom: target for atom, target in REVERSED.items() if atom != 6},
    )
    third_state = StateResponses(
        third,
        {
            "base": _response(
                third, IDENTITY, ((6, 4, 2), (4, 2, 3), (4, 2, 1)), "base"
            ),
            "soft": _response(
                third, IDENTITY, ((6, 5, 3), (5, 3, 3), (float("nan"), 2, 1)), "soft"
            ),
        },
        IDENTITY,
    )
    return (
        {"wanted": preferred, "other A": alternative, "other B": third_state},
        {
            "preferred_state": "wanted",
            "sites": {
                "selective": (0,),
                "opposite": (1,),
                "partial": (2,),
                "missing atom": (0, 6),
            },
            "functional_atoms": FUNCTIONAL,
            "control_regions": CONTROLS,
        },
    )


def test_state_selectivity_uses_worst_matched_difference_and_preserves_coverage(inputs):
    states, options = inputs
    result = prioritize_state_selective_sites(states, **options)
    selective, opposite, partial, missing = result.sites

    assert result.common_configurations == ("base", "soft")
    assert result.missing_configurations == {
        "wanted": (),
        "other A": ("extra",),
        "other B": ("extra",),
    }
    assert (selective.score, opposite.score) == (1, -3)
    assert result.ranks == {
        "selective": 1,
        "opposite": 2,
        "partial": None,
        "missing atom": None,
    }
    assert selective.state_atoms["other A"] == (7,)
    assert result.alternative_atom_maps["other A"][0] == 7
    assert selective.changes[0].preferred_contrasts == {"near": 5, "far": 6}
    assert selective.changes[0].alternative_contrasts == {"near": 2, "far": 1}
    assert selective.changes[0].differences == {"near": 3, "far": 5}
    assert partial.status == "insufficient_prs_coverage"
    assert partial.changes[-1].differences == {"near": None, "far": None}
    assert missing.status == "unmapped_site_atoms"
    assert missing.missing_preferred_atoms["other A"] == (6,)


def test_reversing_preferred_state_reverses_each_control_change(inputs):
    states, options = inputs
    reference, member = states["wanted"], states["other A"]
    forward = prioritize_state_selective_sites(
        {"wanted": reference, "other A": member},
        **(options | {"sites": {"selective": (0,)}}),
    )
    backward = prioritize_state_selective_sites(
        {
            "wanted": replace(
                reference,
                atom_map={target: atom for atom, target in member.atom_map.items()},
            ),
            "other A": replace(member, atom_map=None),
        },
        preferred_state="other A",
        sites={"selective": (7,)},
        functional_atoms=(4,),
        control_regions={"near": (3,), "far": (2,)},
    )
    assert backward.sites[0].score == -5
    left = {row.configuration: row.differences for row in forward.sites[0].changes}
    right = {row.configuration: row.differences for row in backward.sites[0].changes}
    assert right == {
        label: {control: -value for control, value in values.items()}
        for label, values in left.items()
    }


def test_no_shared_models_leaves_comparable_selections_unranked(inputs):
    states, options = inputs
    states["other B"] = replace(states["other B"], responses={})
    result = prioritize_state_selective_sites(states, **options)
    assert result.common_configurations == ()
    assert result.regions == {}
    assert result.sites[0].status == "no_common_configurations"
    assert all(rank is None for rank in result.ranks.values())


def test_state_selectivity_rejects_incompatible_settings_and_groups(inputs):
    states, options = inputs
    left = states["other A"]
    left.responses["base"].metadata["cutoff"] = "changed"
    with pytest.raises(ValueError, match="cutoff"):
        prioritize_state_selective_sites(states, **options)
    left.responses["base"].metadata["cutoff"] = "base"
    ref = states["wanted"]
    states["wanted"] = replace(
        ref, receptor=replace(ref.receptor, atom_groups=(0, 1, 2, 3, 4, 5, 0, 7))
    )
    with pytest.raises(ValueError, match="groups must correspond one-to-one"):
        prioritize_state_selective_sites(states, **options)


def test_group_projection_distinguishes_missing_atoms_from_missing_model_groups(inputs):
    states, options = inputs
    states.pop("other B")
    ref = states["wanted"]
    groups = (0, 1, 2, 3, 4, 5, 0, 7)
    states["wanted"] = replace(ref, receptor=replace(ref.receptor, atom_groups=groups))
    for response in ref.responses.values():
        response.metadata["node_map"]["group_index"] = groups
    options["sites"] = {
        "representative present": (0,),
        "atom missing in alternative": (6,),
        "group missing from model": (6, 7),
        "no modeled groups": (7,),
    }

    result = prioritize_state_selective_sites(
        states, **options, minimum_site_group_coverage=0.5
    )
    exact, atom_gap, group_gap, no_groups = result.sites
    assert exact.score == atom_gap.score == group_gap.score == 1
    assert atom_gap.state_atoms == {"wanted": (6,), "other A": ()}
    assert atom_gap.missing_preferred_atoms == {"wanted": (), "other A": (6,)}
    assert group_gap.state_atoms["wanted"] == (6, 7)
    projection = result.site_projections[group_gap.site_id]
    assert projection.preferred_groups == (0, 7)
    assert projection.shared_preferred_groups == (0,)
    assert projection.coverage == 0.5
    assert projection.state_sources == {"wanted": (0,), "other A": (7,)}
    assert result.site_projections[atom_gap.site_id].coverage == 1.0
    assert result.site_projections[no_groups.site_id].coverage == 0.0
    assert no_groups.status == "insufficient_shared_site_groups"
    assert result.ranks[no_groups.site_id] is None

    higher_floor = prioritize_state_selective_sites(
        states, **options, minimum_site_group_coverage=0.8
    )
    assert higher_floor.sites[2].status == "insufficient_shared_site_groups"
    assert not higher_floor.sites[2].changes
    assert higher_floor.site_projections[group_gap.site_id] == projection
    assert (
        higher_floor.ranks[atom_gap.site_id] == higher_floor.ranks[exact.site_id] == 1
    )


def test_group_projection_uses_only_sources_present_in_all_configurations(inputs):
    states, options = inputs
    for state in states.values():
        response = state.responses["soft"]
        target = (state.atom_map or IDENTITY)[2]
        row = response.source_atoms.index(target)
        response.source_atoms.pop(row)
        response.raw = response.raw[:row] + response.raw[row + 1 :]
        response.matrix = response.matrix[:row] + response.matrix[row + 1 :]

    result = prioritize_state_selective_sites(
        states,
        **(options | {"sites": {"two groups": (0, 2)}}),
        minimum_site_group_coverage=0.5,
    )
    assert result.site_projections["two groups"].shared_preferred_groups == (0,)
    assert result.sites[0].score == 1


def test_group_projection_rejects_ambiguous_modeled_representatives(inputs):
    states, options = inputs
    for label, state in states.items():
        groups = list(state.receptor.atom_groups)
        mapping = state.atom_map or IDENTITY
        groups[mapping[1]] = groups[mapping[0]]
        states[label] = replace(
            state, receptor=replace(state.receptor, atom_groups=tuple(groups))
        )
    with pytest.raises(ValueError, match="exactly one shared modeled source"):
        prioritize_state_selective_sites(
            states, **options, minimum_site_group_coverage=1
        )
