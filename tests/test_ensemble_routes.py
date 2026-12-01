from dataclasses import replace

import pytest

from allomt import (
    ReceptorContext,
    RouteContactEnsemble,
    RouteContactFrame,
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
