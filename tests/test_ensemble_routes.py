from dataclasses import replace

import pytest

from allomt import (
    ReceptorContext,
    RouteContactEnsemble,
    RouteContactFrame,
    RouteFamily,
    compare_ensemble_routes,
)

REFERENCE = ReceptorContext("reference", "A", (0, 1, 2, 3, 0))
PATHS = {"via 1": (0, 1, 3), "via 2": (0, 2, 3)}


def _ensemble(frames, **options):
    return replace(
        RouteContactEnsemble(
            REFERENCE, (0, 1, 2, 3), frames, "same contacts", "analytic weights"
        ),
        **options,
    )


@pytest.mark.parametrize("container", [set, frozenset, dict.fromkeys])
def test_reject_ambiguous_paths_before_consuming_frames(container):
    path = (0, 2, 1, 3)
    frame = RouteContactFrame(0, ((0, 2), (2, 1), (1, 3)))
    frames = iter((frame,))
    with pytest.raises(TypeError, match="ordered"):
        compare_ensemble_routes(
            {"sample": _ensemble(frames)},
            reference=REFERENCE,
            routes={"other": (0, 3), "via": container(path)},
            route_families={"pair": RouteFamily(("other", "via"))},
        )
    result = compare_ensemble_routes(
        {"sample": _ensemble(frames)},
        reference=REFERENCE,
        routes={"via": iter(path)},
        route_families={"family": RouteFamily(("via",))},
    )
    assert result.routes["via"] == path
    assert result.ensembles["sample"].route_support["via"].support_in_observed == 1
    family = result.route_families["family"].ensembles["sample"]
    assert family.any_route.support_in_observed == 1


def test_route_support_requires_simultaneous_contacts_and_tracks_weighted_coverage():
    early = _ensemble(
        iter(
            (
                RouteContactFrame(0, ((0, 1), (2, 0), (2, 3))),
                RouteContactFrame(1, ((1, 3),)),
            )
        )
    )
    other = ReceptorContext("mapped condition", "A", (20, 21, 22, 23))
    later = _ensemble(
        iter(
            (
                RouteContactFrame(4, ((1, 3), (0, 3), (3, 0)), weight=2),
                RouteContactFrame(9, ((1, 3),), observed_atoms=(0, 1, 3)),
                RouteContactFrame(12, (), observed_atoms=()),
            )
        ),
        receptor=other,
        reference_atoms=(3, 0, 2, 1),
    )
    result = compare_ensemble_routes(
        {"early": early, "later": later},
        reference=REFERENCE,
        routes=PATHS,
        baseline="early",
    )
    base = result.ensembles["early"]
    assert base.route_support["via 1"].support_bounds == (0, 0)
    marginal = {row.atoms: row.support for row in base.edge_support}
    assert (
        marginal[0, 1].support_in_observed == marginal[1, 3].support_in_observed == 0.5
    )
    assert base.route_support["via 2"].support_bounds == (0.5, 0.5)

    member = result.ensembles["later"]
    assert member.reference_to_ensemble_atoms == {3: 0, 0: 1, 2: 2, 1: 3}
    assert member.frame_weights == {4: 2, 9: 1, 12: 1}
    route = member.route_support["via 1"]
    assert route.observed_frames == 2 and route.supporting_frames == 1
    assert route.coverage == 0.75
    assert route.support_in_observed == pytest.approx(2 / 3)
    assert route.support_bounds == (0.5, 0.75)
    assert member.node_coverage == {0: 0.75, 1: 0.75, 2: 0.5, 3: 0.75}
    assert result.changes["later"]["via 1"].direction == "increased"
    assert result.changes["later"]["via 1"].difference_bounds == (0.5, 0.75)
    assert result.changes["later"]["via 2"].direction == "unresolved"
    assert result.changes["later"]["via 2"].difference_bounds == (-0.5, 0)


def test_reordering_keeps_small_missing_and_observed_weights():
    frames = (
        RouteContactFrame(0, (), weight=1e16),
        RouteContactFrame(1, ((0, 1), (1, 3)), weight=1),
        RouteContactFrame(2, (), weight=1, observed_atoms=()),
        RouteContactFrame(3, (), weight=0),
    )
    result = compare_ensemble_routes(
        {"forward": _ensemble(frames), "reverse": _ensemble(reversed(frames))},
        reference=REFERENCE,
        routes=PATHS,
        baseline="forward",
    )
    for cohort in result.ensembles.values():
        support = cohort.route_support["via 1"]
        assert cohort.total_weight == 10**16 + 2
        assert support.coverage == cohort.node_coverage[1] < 1
        assert support.support_bounds == (1 / (10**16 + 2), 2 / (10**16 + 2))
        assert support.observed_frames == 3
    assert result.changes["reverse"]["via 1"].direction == "unresolved"


def test_complete_empty_and_partially_unmapped_ensembles_have_distinct_support():
    complete = (RouteContactFrame(0, ((0, 1), (1, 3)), 3), RouteContactFrame(1, (), 7))
    partially_mapped = _ensemble((RouteContactFrame(0, ()),), node_atoms=(0, 2, 3))
    result = compare_ensemble_routes(
        {
            "base": _ensemble(complete),
            "identical": _ensemble(complete),
            "empty": _ensemble(()),
            "missing node": partially_mapped,
            "zero weight": _ensemble(
                (RouteContactFrame(0, ((0, 1), (1, 3)), weight=0),)
            ),
            "no contacts": _ensemble((RouteContactFrame(0, ()),)),
        },
        reference=REFERENCE,
        routes=PATHS,
        baseline="base",
    )
    assert result.ensembles["base"].route_support["via 1"].support_bounds == (0.3, 0.3)
    assert result.changes["identical"]["via 1"].direction == "unchanged"
    assert result.changes["empty"]["via 1"].direction == "unavailable"
    assert result.changes["no contacts"]["via 1"].direction == "decreased"
    assert result.ensembles["zero weight"].route_support["via 1"].supporting_frames == 1
    assert result.ensembles["zero weight"].route_support["via 1"].support_bounds is None
    missing = result.ensembles["missing node"]
    assert missing.node_coverage[1] == 0
    assert missing.route_support["via 1"].support_in_observed is None
    assert missing.route_support["via 1"].support_bounds == (0, 1)


@pytest.mark.parametrize(
    ("frames", "message"),
    [
        ((RouteContactFrame(0, ()), RouteContactFrame(0, ())), "only once"),
        ((RouteContactFrame(0, (), weight=float("nan")),), "finite nonnegative"),
        (
            (RouteContactFrame(0, (), 1e308), RouteContactFrame(1, (), 1e308)),
            "total weight",
        ),
        (
            (RouteContactFrame(0, ((0, 1),), observed_atoms=(0, 3)),),
            "distinct observed nodes",
        ),
        ((RouteContactFrame(0, (), observed_atoms=(0, 4)),), "declared ensemble axis"),
    ],
)
def test_invalid_frame_coverage_cannot_be_treated_as_absent_contacts(frames, message):
    with pytest.raises(ValueError, match=message):
        compare_ensemble_routes(
            {"condition": _ensemble(frames)}, reference=REFERENCE, routes=PATHS
        )


def test_comparison_requires_same_contact_definition_and_distinct_route_residues():
    with pytest.raises(ValueError, match="same contact definition"):
        compare_ensemble_routes(
            {
                "base": _ensemble(()),
                "other": _ensemble((), contact_definition="other cutoff"),
            },
            reference=REFERENCE,
            routes=PATHS,
        )
    with pytest.raises(ValueError, match="distinct residue group"):
        compare_ensemble_routes(
            {"base": _ensemble(())}, reference=REFERENCE, routes={"bad": (0, 4, 3)}
        )


def test_equal_marginals_can_hide_coexisting_or_exclusive_routes():
    via_one = ((0, 1), (1, 3))
    via_two = ((0, 2), (2, 3))
    exclusive = _ensemble(
        iter((RouteContactFrame(0, via_one), RouteContactFrame(1, via_two)))
    )
    together = _ensemble(
        iter((RouteContactFrame(9, via_one + via_two), RouteContactFrame(10, ())))
    )
    comparison = compare_ensemble_routes(
        {"exclusive": exclusive, "coexisting": together},
        reference=REFERENCE,
        routes=PATHS,
        baseline="exclusive",
        route_families={"alternatives": RouteFamily(tuple(PATHS), (1, 2))},
    )
    assert all(
        item.direction == "unchanged"
        for item in comparison.changes["coexisting"].values()
    )
    family = comparison.route_families["alternatives"]
    exclusive_result, together_result = family.ensembles.values()
    assert exclusive_result.any_route.support_bounds == (1, 1)
    assert exclusive_result.exactly_one_route.support_bounds == (1, 1)
    assert exclusive_result.multiple_routes.support_bounds == (0, 0)
    assert exclusive_result.masks[1].retained.support_bounds == (0.5, 0.5)
    assert exclusive_result.masks[1].lost.support_bounds == (0.5, 0.5)
    assert together_result.any_route.support_bounds == (0.5, 0.5)
    assert together_result.multiple_routes.support_bounds == (0.5, 0.5)
    assert together_result.masks[1].lost.support_bounds == (0, 0)
    assert [
        (row.routes, row.structure_indices, row.frames, row.weight)
        for row in together_result.patterns
    ] == [((), (10,), 1, 1), (tuple(PATHS), (9,), 1, 1)]
    assert family.changes["coexisting"].any_route.direction == "decreased"
    assert family.changes["coexisting"].multiple_routes.direction == "increased"
    assert family.changes["coexisting"].mask_loss[1].difference_bounds == (-0.5, -0.5)


def test_family_and_masks_use_the_same_weighted_complete_frame_cohort():
    contacts = ((0, 1), (1, 3))
    ensemble = _ensemble(
        (
            RouteContactFrame(0, contacts, weight=3, observed_atoms=(0, 1, 3)),
            RouteContactFrame(1, contacts + ((0, 2), (2, 3))),
        )
    )
    comparison = compare_ensemble_routes(
        {"condition": ensemble},
        reference=REFERENCE,
        routes=PATHS,
        route_families={"alternatives": RouteFamily(tuple(PATHS), (1,))},
    )
    assert comparison.ensembles["condition"].route_support["via 1"].coverage == 1
    outcome = comparison.route_families["alternatives"].ensembles["condition"]
    assert outcome.any_route.coverage == outcome.masks[1].lost.coverage == 0.25
    assert outcome.multiple_routes.support_bounds == (0.25, 1)
    assert outcome.masks[1].retained.support_bounds == (0.25, 1)
    assert outcome.masks[1].lost.support_bounds == (0, 0.75)
    assert len(outcome.patterns) == 1
    assert outcome.patterns[0].weight == 1


def test_a_shared_intermediate_can_remove_every_supplied_route():
    paths = {"short route": (0, 1, 3), "long route": (0, 1, 2, 3)}
    frames = (RouteContactFrame(0, ((0, 1), (1, 3), (1, 2), (2, 3))),)
    result = compare_ensemble_routes(
        {"condition": _ensemble(frames)},
        reference=REFERENCE,
        routes=paths,
        route_families={"alternatives": RouteFamily(tuple(paths), (1,))},
    )
    outcome = result.route_families["alternatives"].ensembles["condition"]
    assert outcome.masks[1].lost == outcome.any_route
    assert outcome.masks[1].retained.support_bounds == (0, 0)


@pytest.mark.parametrize(
    ("routes", "family", "message"),
    [
        (PATHS, RouteFamily(("via 1", "via 1")), "distinct named routes"),
        (
            {**PATHS, "via 2": (0, 1, 3)},
            RouteFamily(tuple(PATHS)),
            "paths in a family must be distinct",
        ),
        (
            {**PATHS, "via 2": (1, 2, 3)},
            RouteFamily(tuple(PATHS)),
            "same ordered endpoints",
        ),
        (PATHS, RouteFamily(tuple(PATHS), (0,)), "internal route atoms"),
    ],
)
def test_route_families_reject_ambiguous_paths_and_masks(routes, family, message):
    with pytest.raises(ValueError, match=message):
        compare_ensemble_routes(
            {"condition": _ensemble(())},
            reference=REFERENCE,
            routes=routes,
            route_families={"alternatives": family},
        )
