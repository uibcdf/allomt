from dataclasses import replace

import pytest

from allomt import (
    ReceptorContext,
    RouteContactEnsemble,
    RouteContactFrame,
    RouteFamily,
    SiteFrameAvailability,
    compare_ensemble_routes,
    compare_ensemble_site_availability,
)

RECEPTOR = ReceptorContext("test ensemble", "A", (0, 1, 2, 3))
PATHS = {"via 1": (0, 1, 3), "via 2": (0, 2, 3)}
CONTACTS = ((0, 1), (1, 3))
OPTIONS = {
    "site_id": "candidate",
    "site_definition": "analytic geometry",
    "route_family": "alternatives",
}


def _routes(ensembles, baseline=None):
    return compare_ensemble_routes(
        {
            label: RouteContactEnsemble(
                RECEPTOR, (0, 1, 2, 3), frames, "analytic contacts", "declared weights"
            )
            for label, frames in ensembles.items()
        },
        reference=RECEPTOR,
        routes=PATHS,
        baseline=baseline,
        route_families={"alternatives": RouteFamily(tuple(PATHS), (1, 2))},
    )


def _site(observations):
    return SiteFrameAvailability(
        RECEPTOR, observations, "independent analytic geometry"
    )


def test_same_marginals_give_different_joint_support_when_frames_are_aligned():
    frames = (RouteContactFrame(0, CONTACTS), RouteContactFrame(1, ()))
    routes = _routes({"joint": frames, "separated": frames}, baseline="joint")
    geometry = {
        "joint": _site({1: False, 0: True}),
        "separated": _site({0: False, 1: True}),
    }
    comparison = compare_ensemble_site_availability(
        routes, **OPTIONS, availability=geometry
    )

    aligned, separated = comparison.ensembles.values()
    assert aligned.site_available == separated.site_available
    assert aligned.route_available == separated.route_available
    assert aligned.simultaneous.support_bounds == (0.5, 0.5)
    assert aligned.simultaneous_structure_indices == (0,)
    assert not separated.simultaneous_structure_indices
    assert aligned.route_when_site_available.support_bounds == (1, 1)
    assert separated.route_when_site_available.support_bounds == (0, 0)
    assert separated.route_when_site_unavailable.support_bounds == (1, 1)
    assert comparison.changes["separated"].difference_bounds == (-0.5, -0.5)


def test_partial_observations_keep_weights_and_known_absences_with_or_without_mask():
    frames = (
        RouteContactFrame(0, CONTACTS, weight=2),
        RouteContactFrame(1, CONTACTS),
        RouteContactFrame(2, (), weight=3, observed_atoms=()),
        RouteContactFrame(3, (), weight=4),
        RouteContactFrame(4, (), weight=3, observed_atoms=()),
    )
    routes = _routes({"condition": frames})
    geometry = {"condition": _site({0: True, 1: None, 2: False, 4: True})}
    comparison = compare_ensemble_site_availability(
        routes, **OPTIONS, availability=geometry
    )
    result = comparison.ensembles["condition"]
    assert result.observations.frames == geometry["condition"].frames
    assert result.simultaneous.observed_frames == 3
    assert result.simultaneous.observed_weight == 9
    assert result.simultaneous.support_bounds == pytest.approx((2 / 13, 6 / 13))
    assert result.site_available.coverage == pytest.approx(8 / 13)
    assert result.route_when_site_available.coverage == 0.4
    assert result.route_when_site_available.support_bounds == (0.4, 1)
    assert result.route_when_site_unavailable.support_bounds == (0, 1)

    masked = compare_ensemble_site_availability(
        routes, **OPTIONS, availability=geometry, mask_atom=1
    )
    retained = masked.ensembles["condition"]
    assert not retained.simultaneous_structure_indices
    assert retained.simultaneous.observed_weight == 10
    assert retained.simultaneous.support_bounds == pytest.approx((0, 3 / 13))


def test_missing_site_ensemble_remains_unknown_where_a_route_exists():
    frames = (RouteContactFrame(0, CONTACTS), RouteContactFrame(1, ()))
    routes = _routes({"condition": frames})
    comparison = compare_ensemble_site_availability(routes, **OPTIONS, availability={})
    result = comparison.ensembles["condition"]
    assert result.observations is None
    assert result.site_available.support_bounds == (0, 1)
    assert result.simultaneous.support_bounds == (0, 0.5)
    assert result.route_when_site_available.support_bounds is None


@pytest.mark.parametrize(
    ("availability", "message"),
    [
        ({"other": _site({0: True})}, "declared route ensembles"),
        ({"condition": _site({1: False})}, "frames in the route ensemble"),
        ({"condition": _site({0: 0})}, "True, False or None"),
        (
            {
                "condition": replace(
                    _site({0: True}), receptor=replace(RECEPTOR, source_id="other")
                )
            },
            "same prepared ensemble",
        ),
    ],
)
def test_observations_must_preserve_frame_identity_and_value_semantics(
    availability, message
):
    routes = _routes({"condition": (RouteContactFrame(0, CONTACTS),)})
    with pytest.raises(ValueError, match=message):
        compare_ensemble_site_availability(routes, **OPTIONS, availability=availability)


def test_unknown_mask_cannot_be_applied_to_the_joint_support():
    routes = _routes({"condition": (RouteContactFrame(0, CONTACTS),)})
    with pytest.raises(ValueError, match="mask must already be evaluated"):
        compare_ensemble_site_availability(
            routes, **OPTIONS, availability={}, mask_atom=3
        )
