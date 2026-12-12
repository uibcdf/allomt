from dataclasses import replace
from types import SimpleNamespace

import pytest

from allomt import (
    AllostericCandidateEvidence,
    AllostericDesignObjective,
    CandidatePose,
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
    EnsemblePocketFootprint,
    EnsembleSiteCandidate,
    EnsembleSiteCriterion,
    EnsembleSiteObjective,
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    ReceptorContext,
    RouteContactEnsemble,
    RouteContactFrame,
    RouteFamily,
    SiteFrameAvailability,
    StatePopulationContext,
    capture_ensemble_site_features,
    compare_ensemble_routes,
    evaluate_site_poses,
    generate_site_pharmacophores,
    select_allosteric_candidates,
    select_ensemble_sites,
)

CONTACTS = ((0, 1), (1, 2))
OPEN = ReceptorContext(
    "open prepared receptor", "A", (0, 1, 2, 0), chemical_state="ionized"
)
CLOSED = replace(OPEN, source_id="closed prepared receptor")
PROVENANCE = "recorded provider pocket observations"
ACCESS = EnsembleSiteCriterion("availability", "open", minimum=0.5, comparator="closed")
JOINT = EnsembleSiteCriterion(
    "simultaneous", "open", minimum=0.5, comparator="closed", minimum_coverage=0.5
)


def _routes():
    def cohort(receptor, frames):
        return RouteContactEnsemble(
            receptor, (0, 1, 2), frames, "contacts", "frame weights", (0, 1, 2)
        )

    return compare_ensemble_routes(
        {
            "open": cohort(
                OPEN,
                (
                    RouteContactFrame(2, CONTACTS, weight=2),
                    RouteContactFrame(5, (), weight=2),
                    RouteContactFrame(8, CONTACTS, weight=0),
                ),
            ),
            "closed": cohort(CLOSED, (RouteContactFrame(2, CONTACTS),)),
        },
        reference=OPEN,
        routes={"via one": (0, 1, 2), "direct": (0, 2)},
        route_families={"site to receiver": RouteFamily(("via one", "direct"))},
    )


def _footprint(frame, *, receptor=OPEN):
    return EnsemblePocketFootprint(
        "open", replace(receptor, structure_index=frame), "native-key", (3, 0)
    )


def _candidate(label, available, *, footprints=(), closed=False):
    return EnsembleSiteCandidate(
        label,
        "declared detector rule",
        "site to receiver",
        {
            "open": SiteFrameAvailability(OPEN, available, PROVENANCE),
            "closed": SiteFrameAvailability(CLOSED, {2: closed}, PROVENANCE),
        },
        footprints,
    )


@pytest.mark.parametrize(
    "weights,expected",
    [((1,) * 10, 0.5), ((1, 3), 0.25), ((3, 5), 0.375)],
)
def test_weight_scale_and_order_preserve_route_and_site_decisions(weights, expected):
    def cohort(scale, adjustment=0):
        frames = [
            RouteContactFrame(
                i,
                CONTACTS if i % 2 == 0 else (),
                scale * (weight + (adjustment if i == 0 else 0)),
            )
            for i, weight in enumerate(weights)
        ]
        if scale != 1:
            frames.reverse()
        return RouteContactEnsemble(OPEN, (0, 1, 2), frames, "contacts", "relative")

    cohorts = {
        "base": cohort(1),
        "scaled": cohort(0.1),
        "more": cohort(1, 1e-12),
        "less": cohort(1, -1e-12),
    }
    comparison = compare_ensemble_routes(
        cohorts,
        reference=OPEN,
        routes={"path": (0, 1, 2)},
        baseline="base",
        route_families={"family": RouteFamily(("path",), (1,))},
    )
    observations = SiteFrameAvailability(
        OPEN, dict.fromkeys(range(len(weights)), True), PROVENANCE
    )
    candidate = EnsembleSiteCandidate(
        "site", "always present", "family", dict.fromkeys(cohorts, observations)
    )
    rules = tuple(
        EnsembleSiteCriterion(
            "simultaneous",
            label,
            minimum=expected,
            maximum=expected,
            minimum_coverage=1,
        )
        for label in cohorts
    )
    decision = select_ensemble_sites(
        comparison, [candidate], objective=EnsembleSiteObjective("base", rules)
    ).decisions["site"]
    assert [row.status for row in decision.criteria] == [
        "meets",
        "meets",
        "fails",
        "fails",
    ]
    family = comparison.route_families["family"]
    for label, direction in (
        ("scaled", "unchanged"),
        ("more", "increased"),
        ("less", "decreased"),
    ):
        change = comparison.changes[label]["path"]
        assert change.direction == direction
        assert (
            family.changes[label].mask_loss[1]
            == decision.evidence.changes[label]
            == change
        )
    assert comparison.changes["scaled"]["path"].difference_bounds == (0, 0)
    scaled = comparison.ensembles["scaled"]
    assert scaled.node_coverage == {0: 1, 1: 1, 2: 1}
    joint = decision.evidence.ensembles["scaled"]
    assert (
        joint.simultaneous
        == joint.route_when_site_available
        == scaled.route_support["path"]
    )
    assert joint.simultaneous.coverage == 1
    assert joint.simultaneous.support_bounds == pytest.approx(
        (expected, expected), abs=1e-16
    )


def test_access_baseline_passes_pockets_with_different_same_frame_route_support():
    together = _candidate(
        "aligned",
        {2: True, 5: False, 8: True},
        footprints=(_footprint(2), _footprint(8)),
    )
    separated = _candidate(
        "separated", {2: False, 5: True}, footprints=(_footprint(5),)
    )
    missing = _candidate("unknown route overlap", {2: None, 5: True})
    comparison = _routes()
    access = select_ensemble_sites(
        comparison,
        (together, separated, missing),
        objective=EnsembleSiteObjective("open", (ACCESS,)),
    )
    joint = select_ensemble_sites(
        comparison,
        (together, separated, missing),
        objective=EnsembleSiteObjective("open", (ACCESS, JOINT)),
    )
    assert access.selected == ("aligned", "separated", "unknown route overlap")
    assert access.decisions["separated"].handoffs == ()
    assert joint.selected == ("aligned",)
    assert joint.decisions["aligned"].handoffs == (_footprint(2),)
    assert joint.decisions["separated"].criteria[1].support_bounds == (0, 0)
    assert joint.decisions["separated"].status == "fails"
    unresolved = joint.decisions["unknown route overlap"]
    assert unresolved.status == "unresolved"
    assert unresolved.criteria[1].support_bounds == (0, 0.5)
    assert unresolved.criteria[1].support_in_observed == 0
    assert unresolved.criteria[1].coverage == {"open": 0.5, "closed": 1.0}


def test_rescaling_preserves_inclusive_difference_and_coverage_limits():
    def cohort(first, second):
        frames = (
            RouteContactFrame(0, CONTACTS, first),
            RouteContactFrame(1, (), second),
        )
        return RouteContactEnsemble(OPEN, (0, 1, 2), frames, "contacts", "relative")

    comparison = compare_ensemble_routes(
        {
            "base": cohort(1, 1),
            "open": cohort(15, 12),
            "scaled": cohort(15 * 0.1, 12 * 0.1),
        },
        reference=OPEN,
        routes={"path": (0, 1, 2)},
        route_families={"family": RouteFamily(("path",))},
    )
    available = SiteFrameAvailability(OPEN, {0: True}, PROVENANCE)
    site = EnsembleSiteCandidate(
        "site", "present", "family", dict.fromkeys(comparison.ensembles, available)
    )
    rules = tuple(
        EnsembleSiteCriterion(
            "simultaneous", label, minimum=1 / 18, maximum=1 / 18, comparator="base"
        )
        for label in ("open", "scaled")
    ) + (
        EnsembleSiteCriterion(
            "availability", "scaled", minimum=5 / 9, minimum_coverage=5 / 9
        ),
    )
    result = select_ensemble_sites(
        comparison, [site], objective=EnsembleSiteObjective("open", rules)
    )
    assert result.selected == ("site",)


def test_criteria_keep_incomplete_comparators_and_coverage_gates():
    candidate = _candidate("site", {2: True, 5: True}, closed=None)
    at_least_half = EnsembleSiteCriterion("simultaneous", "open", minimum=0.5)
    objective = EnsembleSiteObjective("open", (at_least_half, JOINT))
    decisions = select_ensemble_sites(
        _routes(), [candidate], objective=objective
    ).decisions
    absolute, relative = decisions["site"].criteria
    assert absolute.status == "meets"
    assert relative.status == "unresolved"
    assert relative.reason == "missing_support"
    assert relative.support_bounds == (-0.5, 0.5)

    candidate = _candidate("site", {2: True})
    high_coverage = replace(ACCESS, minimum_coverage=0.75)
    objective = EnsembleSiteObjective("open", (high_coverage,))
    decisions = select_ensemble_sites(
        _routes(), [candidate], objective=objective
    ).decisions
    assert decisions["site"].criteria[0].reason == "insufficient_coverage"


@pytest.mark.parametrize("missing", [1e-16, 1e-20])
def test_small_missing_weight_cannot_satisfy_complete_support_or_coverage(missing):
    frames = (
        RouteContactFrame(0, CONTACTS),
        RouteContactFrame(1, (), missing, observed_atoms=()),
    )
    cohort = RouteContactEnsemble(OPEN, (0, 1, 2), frames, "contacts", "relative")
    comparison = compare_ensemble_routes(
        {"open": cohort},
        reference=OPEN,
        routes={"path": (0, 1, 2)},
        route_families={"family": RouteFamily(("path",))},
    )
    observations = SiteFrameAvailability(OPEN, {0: True, 1: True}, PROVENANCE)
    candidate = EnsembleSiteCandidate(
        "site", "present", "family", {"open": observations}
    )
    rule = EnsembleSiteCriterion("simultaneous", "open", minimum=1)
    objective = EnsembleSiteObjective("open", (rule, replace(rule, minimum_coverage=1)))
    result = select_ensemble_sites(comparison, [candidate], objective=objective)
    support, coverage = result.decisions["site"].criteria
    assert support.support_bounds[0] < 1 == support.support_bounds[1]
    assert support.status == "unresolved"
    assert coverage.reason == "insufficient_coverage"


@pytest.mark.parametrize(
    "footprints,match",
    [
        ((_footprint(5),), "available pocket frame"),
        ((_footprint(2, receptor=CLOSED),), "same prepared receptor"),
        ((_footprint(2), _footprint(2)), "one footprint"),
    ],
)
def test_rejects_unobserved_mismatched_or_duplicate_footprints(footprints, match):
    candidate = _candidate("site", {2: True, 5: False}, footprints=footprints)
    with pytest.raises(ValueError, match=match):
        select_ensemble_sites(
            _routes(), [candidate], objective=EnsembleSiteObjective("open", (ACCESS,))
        )


@pytest.fixture
def ensemble_features():
    site = _candidate(
        "site", {2: True, 5: True}, footprints=(_footprint(2), _footprint(5))
    )
    result = select_ensemble_sites(
        _routes(), [site], objective=EnsembleSiteObjective("open", (ACCESS, JOINT))
    )
    system = object()
    captured = []

    def capture(system_arg, **kwargs):
        assert system_arg is system
        captured.append(kwargs)
        return {
            "selected_atom_indices": kwargs["selection"],
            "structure_index": kwargs["structure_index"],
            "chemical_state": kwargs["chemical_state"],
            "features": [{"atom_indices": [3]}],
        }

    def handoff(source, frame):
        return capture_ensemble_site_features(
            system,
            result,
            site_id="site",
            source_id=source,
            structure_index=frame,
            capture=capture,
            families=["aromatic ring"],
        )

    with pytest.raises(ValueError, match="eligible pocket observation"):
        handoff(CLOSED.source_id, 2)
    with pytest.raises(ValueError, match="eligible pocket observation"):
        handoff(OPEN.source_id, 5)
    assert not captured
    features = handoff(OPEN.source_id, 2)
    assert captured == [
        {
            "selection": [3, 0],
            "structure_index": 2,
            "chemical_state": "ionized",
            "features": ["aromatic ring"],
        }
    ]
    assert features.footprint == _footprint(2)
    assert features.decision is result.decisions["site"]
    return features


def _generate(features):
    interaction = SimpleNamespace(
        feature_name="aromatic",
        metadata={
            "structure_index": 2,
            "chemical_state": "ionized",
            "atom_indices": [3],
            "source_feature_index": 0,
        },
    )
    key = {"hypothesis_id": "first"}
    native_model = SimpleNamespace(
        interaction_sites=[interaction], metadata={"generation": key}
    )

    def generate(inventory):
        assert inventory is features.inventory
        return {
            "models": [native_model],
            "report": {"hypotheses": [key]},
            "complete": True,
        }

    return generate, native_model


def test_provider_handoff_uses_observed_frame_and_original_non_model_atom(
    ensemble_features,
):
    features = ensemble_features
    generate, native_model = _generate(features)
    hypotheses = generate_site_pharmacophores(features, generate=generate)
    assert hypotheses.models == (native_model,)
    native_model.interaction_sites[0].metadata["structure_index"] = 5
    with pytest.raises(ValueError, match="assessed frame"):
        generate_site_pharmacophores(features, generate=generate)


def test_ensemble_poses_retain_the_frame_and_match_the_common_site(ensemble_features):
    generate, model = _generate(ensemble_features)
    hypotheses = generate_site_pharmacophores(ensemble_features, generate=generate)
    pose = CandidatePose(
        "compound", "p1", object(), structure_index=7, chemical_state="ligand"
    )
    calls = []

    def evaluator(query):
        calls.append(query)

        def evaluate(system, **kwargs):
            assert system is pose.molecular_system
            return dict(kwargs, model_metadata=query.metadata)

        return SimpleNamespace(evaluate=evaluate)

    def evaluate(source, frame):
        return evaluate_site_poses(
            hypotheses,
            [pose],
            receptor_source_id=source,
            receptor_structure_index=frame,
            evaluator=evaluator,
        )

    for source, frame in ((CLOSED.source_id, 2), (OPEN.source_id, 5)):
        with pytest.raises(ValueError, match="receptor source and frame"):
            evaluate(source, frame)
    assert not calls
    poses = evaluate(OPEN.source_id, 2)
    assert calls == [model]
    assert poses.pharmacophores.features.footprint == _footprint(2)
    (pair,) = poses.evaluations
    assert pair.hypothesis_id == "first"
    assert (pair.result["structure_index"], pair.result["chemical_state"]) == (
        7,
        "ligand",
    )

    objective = AllostericDesignObjective(
        FunctionalDesignObjective(
            "target",
            "response",
            "probe",
            "assay",
            "AU",
            "uM",
            (
                FunctionalDesignCriterion(
                    "intervention_at_fixed_probe", 1, 2, minimum=1
                ),
            ),
        ),
        ConformationalDesignObjective(
            StatePopulationContext(
                "target", "open", "selected state", "assay", probe="probe at 1.0 uM"
            ),
            (ConformationalDesignCriterion("dimensionless", minimum=0.1),),
        ),
    )

    def match(compound, site_id):
        evidence = AllostericCandidateEvidence(site_id=site_id, site_poses=poses)
        (row,) = select_allosteric_candidates(
            {compound: evidence}, objective=objective
        ).decisions
        assert row.status == "unresolved"
        return row.site_pose_match

    assert match("compound", "site").status == "compatible"
    assert match("compound", "native-key").mismatches == ("site_id",)
    assert match("other", "site").mismatches == ("candidate_id",)
