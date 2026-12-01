from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from allomt import (
    FunctionalDistances,
    ReceptorContext,
    ReferenceMapping,
    analyze_candidate_sites,
    evaluate_site_recovery,
    prioritize_matched_sites,
)


@pytest.fixture
def comparison():
    groups = (*range(9), 10, 10, 11, 12, 13)
    receptor = ReceptorContext("matched control", "A", groups)
    sources = (*range(9), 13)
    nodes = sources + (10, 11)

    def response(values, modes):
        return SimpleNamespace(
            source_atoms=sources,
            receiver_atoms=(10, 11),
            raw=((1, 1),) * len(sources),
            matrix=tuple((value, 1) for value in values),
            normalized=True,
            n_modes=modes,
            total_modes=5,
            metadata={
                "source_frame": 0,
                "units": "normalized spring units",
                "node_map": {
                    "atom_index": nodes,
                    "group_index": tuple(groups[atom] for atom in nodes),
                },
            },
            attribution={"references": ["PRS"]},
        )

    analysis = analyze_candidate_sites(
        {
            "short": response((16, 15, 15, 14, 7, 2, 3, 4, 40, 1), 2),
            "long": response((16, 16, 16, 14, 7, 3, 2, 3, 40, 1), 5),
        },
        receptor=receptor,
        sites={
            **{f"site {atom}": (atom,) for atom in range(8)},
            "spans site 4": (4, 5),
            "overlap": (8, 9),
            "missing": (12,),
            "isolated": (13,),
        },
        functional_atoms=(10,),
        control_regions={"control": (11,)},
        geometry_scores={},
    )
    source_axis = tuple(reversed(sources))
    by_atom = (1, 1.1, 1.2, 0.95, 2.2, 2.3, 2.15, 2.3, 0.2, 0, 0, 0, 0, 9)
    distances = tuple((by_atom[atom],) for atom in source_axis)
    geometry = FunctionalDistances(
        receptor, source_axis, (10,), distances, "analytic distance matrix"
    )
    return analysis, geometry


def _get_value(quantity, *, to_unit):
    assert to_unit == "nm"
    return 0.4 if quantity == "0.4 nm" else quantity


def test_matched_ranking_uses_same_geometry_controls_across_modes(comparison):
    analysis, geometry = comparison
    get_value = Mock(side_effect=_get_value)
    result = prioritize_matched_sites(
        analysis, geometry=geometry, distance_tolerance="0.4 nm", get_value=get_value
    )
    pockets = {entry.site.site_id: entry for entry in result.pockets}

    assert analysis.selected.site_id == "overlap"
    assert result.ranks["distal_functional_prs"]["site 0"] == 1
    assert result.ranks["distal_functional_prs"]["overlap"] is None
    assert pockets["overlap"].status == "overlaps_functional_region"
    assert result.selection_method == "matched_pocket_contrast"
    assert result.selected.site_id == "site 4"
    assert result.selected.atoms == (4,)
    assert result.ranks["matched_pocket_contrast"]["site 4"] == 1
    assert pockets["site 4"].controls == ("site 5", "site 6", "site 7")
    assert pockets["site 4"].mean_nearest_distance == 2.2
    assert tuple(
        (row.configuration, row.control_median_prs, row.excess_prs)
        for row in pockets["site 4"].responses
    ) == (
        ("short", 3, 4),
        ("long", 3, 4),
    )
    assert pockets["missing"].status == "no_comparable_prs"
    assert pockets["spans site 4"].controls == ()
    assert pockets["isolated"].status == "insufficient_controls"
    assert result.ranks["matched_pocket_contrast"]["isolated"] is None
    assert result.distance_unit == "nm"
    assert get_value.call_count == 2

    recovery = evaluate_site_recovery(
        analysis,
        (ReferenceMapping("known location", "analytic control", 1, (4,)),),
        top_k=1,
        additional_rankings=result.ranks,
    )
    assert recovery.matched_sites == ("site 4",)
    assert recovery.rankings[-1].outcome == "recovered"
    assert recovery.rankings[-1].best_rank == 1
    assert recovery.rankings[-2].outcome == "rank_miss"


def test_sparse_controls_keep_distal_prs_as_explicit_fallback(comparison):
    analysis, geometry = comparison
    result = prioritize_matched_sites(
        analysis,
        geometry=geometry,
        distance_tolerance="0.4 nm",
        get_value=_get_value,
        minimum_controls=4,
    )
    assert result.selection_method == "distal_functional_prs"
    assert result.selected.site_id == "site 0"
    assert all(
        rank is None for rank in result.ranks["matched_pocket_contrast"].values()
    )


def test_controls_exclude_shared_residues_even_with_a_compatible_size(comparison):
    analysis, geometry = comparison
    result = prioritize_matched_sites(
        analysis,
        geometry=geometry,
        distance_tolerance="0.4 nm",
        get_value=_get_value,
        max_size_ratio=2,
        minimum_controls=2,
    )
    candidate = next(
        entry for entry in result.pockets if entry.site.site_id == "spans site 4"
    )
    assert candidate.controls == ("site 6", "site 7")
    assert candidate.status == "ranked"


def test_geometry_axes_and_recovery_cohort_must_match(comparison):
    analysis, geometry = comparison
    with pytest.raises(ValueError, match="common functional PRS receivers"):
        prioritize_matched_sites(
            analysis,
            geometry=replace(geometry, functional_atoms=(11,)),
            distance_tolerance="0.4 nm",
            get_value=_get_value,
        )
    with pytest.raises(ValueError, match="same candidate IDs"):
        evaluate_site_recovery(
            analysis, (), additional_rankings={"partial ranks": {"site 0": 1}}
        )
