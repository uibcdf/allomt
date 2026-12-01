from types import SimpleNamespace

import pytest

from allomt import (
    CommunicationModel,
    ReceptorContext,
    ReferenceMapping,
    analyze_candidate_sites,
    evaluate_site_recovery,
)


@pytest.fixture
def inputs():
    receptor = ReceptorContext("analytic benchmark", "A", (0, 1, 2, 3, 4, 5))
    response = SimpleNamespace(
        source_atoms=(0, 1),
        receiver_atoms=(3, 4),
        raw=((1, 1), (1, 1)),
        matrix=((8, 9), (6, 1)),
        normalized=True,
        n_modes=2,
        total_modes=5,
        metadata={
            "source_frame": 0,
            "units": "normalized spring units",
            "node_map": {
                "atom_index": [0, 1, 3, 4],
                "group_index": [0, 1, 3, 4],
            },
        },
        attribution={"references": ["PRS"]},
    )
    return {"baseline": response}, {
        "receptor": receptor,
        "sites": {"broad": (0,), "selective": (1,), "unmapped": (2,)},
        "geometry_scores": {"broad": 10, "selective": 5},
        "functional_atoms": (3,),
        "control_regions": {"nonfunctional": (4,)},
    }


def _summarize(recovery):
    return {row.method: (row.outcome, row.best_rank) for row in recovery.rankings}


def test_workflow_evaluates_the_same_structural_match_under_each_ranking(inputs):
    responses, options = inputs
    analysis = analyze_candidate_sites(responses, **options)
    reference = ReferenceMapping("experimental site", "independent control", 2, (1,))
    result = evaluate_site_recovery(analysis, [reference], top_k=1)

    assert analysis.selected.site_id == "selective"
    assert analysis.selected.atoms == (1,)
    assert analysis.communication.status == "not_requested"
    assert analysis.scores["control_contrast"] == {
        "selective": 5,
        "broad": -1,
        "unmapped": None,
    }
    assert result.references[0].coverage == 0.5
    assert result.matched_sites == ("selective",)
    assert _summarize(result) == {
        "geometry": ("rank_miss", 2),
        "functional_prs": ("rank_miss", 2),
        "control_contrast": ("recovered", 1),
    }


def test_geometry_ranks_require_the_caller_to_declare_geometry(inputs):
    responses, options = inputs
    declared = analyze_candidate_sites(responses, **(options | {"geometry_scores": {}}))
    derived = analyze_candidate_sites(
        responses, **(options | {"geometry_scores": None})
    )
    assert all(rank is None for rank in declared.ranks["geometry"].values())
    assert derived.ranks == {
        key: value for key, value in declared.ranks.items() if key != "geometry"
    }


@pytest.mark.parametrize(
    ("reference_groups", "expected_groups", "outcome"),
    [
        ((2,), 1, "unranked"),
        ((5,), 1, "not_detected"),
        ((1,), 3, "reference_unresolved"),
        ((), 1, "reference_unresolved"),
    ],
)
def test_recovery_distinguishes_absent_evidence_from_detection_failure(
    inputs, reference_groups, expected_groups, outcome
):
    responses, options = inputs
    analysis = analyze_candidate_sites(responses, **options)
    result = evaluate_site_recovery(
        analysis,
        [
            ReferenceMapping(
                "experimental site",
                "analytic control",
                expected_groups,
                reference_groups,
            )
        ],
    )
    assert {row.outcome for row in result.rankings} == {outcome}


def test_no_detected_candidates_preserves_explicit_reference_outcome(inputs):
    _, options = inputs
    analysis = analyze_candidate_sites(
        {}, **(options | {"sites": {}, "geometry_scores": {}})
    )
    result = evaluate_site_recovery(
        analysis, [ReferenceMapping("reference", "analytic control", 1, (1,))]
    )
    assert analysis.selected is analysis.regional is None
    assert result.matched_sites == ()
    assert {row.outcome for row in result.rankings} == {"not_detected"}


def test_geometry_remains_available_when_no_mechanical_model_qualifies(inputs):
    _, options = inputs
    analysis = analyze_candidate_sites({}, **options)
    reference = ReferenceMapping("experimental site", "negative control", 1, (0,))
    result = evaluate_site_recovery(analysis, [reference], top_k=1)
    assert analysis.regional is None
    assert _summarize(result) == {
        "geometry": ("recovered", 1),
        "functional_prs": ("unranked", None),
        "control_contrast": ("unranked", None),
    }


def test_equivalent_mappings_are_evaluated_independently(inputs):
    responses, options = inputs
    analysis = analyze_candidate_sites(responses, **options)
    references = [
        ReferenceMapping(label, "symmetry control", 1, (group,))
        for label, group in (("A", 0), ("B", 1))
    ]
    result = evaluate_site_recovery(analysis, references, top_k=1)
    assert result.matched_sites == ("broad", "selective")
    assert max(row.jaccard for row in result.overlaps) == 1.0
    assert {row.outcome for row in result.rankings} == {"recovered"}


def test_selected_atoms_drive_communication_on_the_same_receptor(inputs):
    nx = pytest.importorskip("networkx")
    responses, options = inputs
    model = CommunicationModel(
        options["receptor"],
        (1, 5, 3),
        ((1, 5), (5, 3)),
        ((1, 0.8, 0), (0.8, 1, 0.7), (0, 0.7, 1)),
        "analytic model",
    )
    analysis = analyze_candidate_sites(
        responses,
        **options,
        communication_models={"baseline": model},
        graph_backend=nx,
    )
    assert analysis.selected.atoms == analysis.communication.analysis.site_atoms == (1,)
    assert analysis.communication.status == "available"
    assert analysis.communication.analysis.routes[0].groups == (1, 5, 3)
