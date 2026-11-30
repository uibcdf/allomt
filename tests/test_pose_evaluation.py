from dataclasses import replace
from types import SimpleNamespace

import pytest

from allomt import (
    CandidatePose,
    ReceptorContext,
    SitePharmacophores,
    evaluate_site_poses,
)


@pytest.fixture
def hypotheses():
    receptor = ReceptorContext("receptor", "A+B", (0,), structure_index=4)
    features = SimpleNamespace(assessment=SimpleNamespace(receptor=receptor))
    models = tuple(
        SimpleNamespace(metadata={"generation": {"hypothesis_id": key}})
        for key in ("receptor:0", "receptor:1")
    )
    report = {
        "hypotheses": [
            {"hypothesis_id": "receptor:0"},
            {"hypothesis_id": "receptor:1"},
        ],
        "enumeration": {"remaining": 1},
    }
    return SitePharmacophores(features, models, report, False)


def test_evaluation_retains_assignments_input_and_partial_hypotheses(hypotheses):
    poses = [
        CandidatePose(
            "molecule A",
            "pose 0",
            "source A",
            selection=(2, 3),
            structure_index=1,
            chemical_state=2,
        ),
        CandidatePose("molecule B", "pose 0", "source B"),
    ]
    factories = []
    calls = []
    assignments = [
        {"site_index": 0, "atom_indices": [3], "distance": {"value": 0.1, "unit": "nm"}}
    ]

    def evaluator(model):
        factories.append(model)

        def evaluate(system, **kwargs):
            calls.append((system, kwargs))
            hit = system == "source A" and model is hypotheses.models[0]
            return dict(
                kwargs,
                status="matched" if hit else "not_matched",
                assignments=assignments if hit else [],
                missing_essential_sites=[] if hit else [0],
                model_metadata=model.metadata,
            )

        return SimpleNamespace(evaluate=evaluate)

    result = evaluate_site_poses(
        hypotheses,
        iter(poses),
        receptor_source_id="receptor",
        receptor_structure_index=4,
        evaluator=evaluator,
    )
    assert factories == list(hypotheses.models)
    assert calls[0] == (
        "source A",
        {
            "selection": (2, 3),
            "structure_index": 1,
            "chemical_state": 2,
            "pose_id": "pose 0",
        },
    )
    assert result.pose_keys == (("molecule A", "pose 0"), ("molecule B", "pose 0"))
    assert [row.hypothesis_id for row in result.evaluations] == ["receptor:0"] * 2 + [
        "receptor:1"
    ] * 2
    match, *nonmatches = result.evaluations
    assert match.candidate_id == "molecule A"
    assert match.result["status"] == "matched"
    assert all(row.result["missing_essential_sites"] == [0] for row in nonmatches)
    assignments[0]["atom_indices"].clear()
    assert match.result["assignments"][0]["atom_indices"] == [3]
    assert result.pharmacophores is hypotheses
    assert not result.pharmacophores.complete


def test_empty_and_invalid_inputs_do_not_create_evaluators(hypotheses):
    def unexpected(model):
        pytest.fail("an evaluator should not be created")

    options = dict(
        receptor_source_id="receptor", receptor_structure_index=4, evaluator=unexpected
    )
    pose = CandidatePose("molecule", "pose", object())
    empty = replace(hypotheses, models=(), report={"hypotheses": []})
    result = evaluate_site_poses(empty, [pose], **options)
    assert result.pose_keys == (("molecule", "pose"),)
    assert result.evaluations == ()
    assert evaluate_site_poses(hypotheses, (), **options).evaluations == ()
    with pytest.raises(ValueError, match="must be unique"):
        evaluate_site_poses(hypotheses, [pose, pose], **options)
    with pytest.raises(ValueError, match="receptor source and frame"):
        evaluate_site_poses(
            hypotheses, [pose], **dict(options, receptor_structure_index=0)
        )
    with pytest.raises(ValueError, match="hypothesis report"):
        evaluate_site_poses(
            replace(hypotheses, models=hypotheses.models[::-1]), [pose], **options
        )


def test_provider_failures_and_identity_mismatches_are_visible(hypotheses):
    pose = CandidatePose("molecule", "pose", object())
    failure = RuntimeError("unprepared ligand")

    def evaluate(system, **kwargs):
        raise failure

    options = dict(receptor_source_id="receptor", receptor_structure_index=4)
    with pytest.raises(RuntimeError) as exc:
        evaluate_site_poses(
            hypotheses,
            [pose],
            evaluator=lambda _: SimpleNamespace(evaluate=evaluate),
            **options,
        )
    assert exc.value is failure

    def wrong_identity(system, **kwargs):
        return dict(kwargs, pose_id="different pose")

    with pytest.raises(ValueError, match="candidate pose and state"):
        evaluate_site_poses(
            hypotheses,
            [pose],
            evaluator=lambda _: SimpleNamespace(evaluate=wrong_identity),
            **options,
        )

    def wrong_hypothesis(system, **kwargs):
        return dict(kwargs, model_metadata=hypotheses.models[1].metadata)

    with pytest.raises(ValueError, match="retain the evaluated hypothesis"):
        evaluate_site_poses(
            hypotheses,
            [pose],
            evaluator=lambda _: SimpleNamespace(evaluate=wrong_hypothesis),
            **options,
        )
