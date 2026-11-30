from copy import deepcopy
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from allomt import ReceiverChange, ReceptorContext, compare_site_states


@pytest.fixture
def comparison():
    reference = ReceptorContext("reference", "dimer", (0, 0, 1, 1, 2, 3))
    member = ReceptorContext(
        "member", "dimer", (10, 10, 11, 12, 12, 13), structure_index=1
    )
    settings = {
        "type": "AnisotropicNetworkModel",
        "cutoff": {"value": 0.8, "unit": "nm"},
        "spring": {"kind": "uniform", "weight": 1.0},
        "boundary": "isolated",
        "units": "normalized spring units",
    }
    reference_response = SimpleNamespace(
        source_atoms=(0,),
        receiver_atoms=(2, 4, 5),
        raw=((1.0, 1.0, 1.0),),
        matrix=((0.5, 0.5, 0.5),),
        normalized=True,
        n_modes=2,
        total_modes=3,
        metadata={
            **deepcopy(settings),
            "source_frame": 0,
            "node_map": {"atom_index": [0, 2, 4, 5], "group_index": [0, 1, 2, 3]},
        },
        attribution={"references": ["PRS"]},
    )
    member_response = SimpleNamespace(
        source_atoms=(4,),
        receiver_atoms=(5, 2, 0),
        raw=((1.0, 1.0, 1.0),),
        matrix=((0.5, float("nan"), 0.75),),
        normalized=True,
        n_modes=2,
        total_modes=3,
        metadata={
            **deepcopy(settings),
            "source_frame": 1,
            "node_map": {"atom_index": [4, 0, 2, 5], "group_index": [12, 10, 11, 13]},
        },
        attribution={"references": ["PRS"]},
    )
    paired = SimpleNamespace(
        rows=lambda: iter(
            (
                {"reference_atom": 4, "member_atom": 2, "median_delta": None},
                {"reference_atom": 2, "member_atom": 0, "median_delta": 0.25},
                {"reference_atom": 5, "member_atom": 5, "median_delta": 0.0},
            )
        ),
        attribution={"method": "summarize_prs_robustness"},
    )
    options = dict(
        reference_receptor=reference,
        member_receptor=member,
        site_id="candidate site",
        site_atoms=(1,),
        functional_atoms=(4, 3),
        atom_map={0: 4, 1: 3, 2: 0, 3: 1, 4: 2, 5: 5},
        summarize=Mock(return_value=paired),
    )
    return reference_response, member_response, options


def test_state_comparison_retains_functional_changes_in_reference_order(comparison):
    reference, member, options = comparison
    result = compare_site_states(reference, member, **options)

    assert result.changes == (
        ReceiverChange(2, 0, 1, 10, 0.25),
        ReceiverChange(4, 2, 2, 11, None),
    )
    assert result.site_id == "candidate site"
    assert result.reference.sites[0].site_atoms == (1,)
    assert result.member.sites[0].site_atoms == (3,)
    assert result.reference.functional_atoms == (4, 3)
    assert result.member.functional_atoms == (2, 1)
    assert result.attribution == {"method": "summarize_prs_robustness"}
    options["summarize"].assert_called_once_with(
        {result.site_id: reference},
        {result.site_id: member},
        atom_map=options["atom_map"],
        source_atoms=(0,),
        measure="normalized",
    )


def test_state_comparison_rejects_different_model_settings(comparison):
    reference, member, options = comparison
    member.metadata["cutoff"]["value"] = 1.0
    with pytest.raises(ValueError, match="matching PRS 'cutoff' settings"):
        compare_site_states(reference, member, **options)
    options["summarize"].assert_not_called()


def test_state_comparison_rejects_inconsistent_site_projection(comparison):
    reference, member, options = comparison
    options["atom_map"][1], options["atom_map"][3] = 1, 3
    with pytest.raises(ValueError, match="same mapped site sources"):
        compare_site_states(reference, member, **options)
    options["summarize"].assert_not_called()
