import pytest

from allomt import (
    DesignDecisionExecutionFailure,
    EnsembleSiteCandidate,
    EnsembleSiteCriterion,
    EnsembleSiteObjective,
    EnsembleSitePanelObservation,
    EnsembleSitePanelReference,
    ReceptorContext,
    RouteContactEnsemble,
    RouteContactFrame,
    RouteFamily,
    SiteFrameAvailability,
    compare_ensemble_routes,
    evaluate_ensemble_site_relay_panel,
)

RECEPTOR = ReceptorContext("reference receptor", "A", (0, 1, 2, 3, 4))
CRITERIA = tuple(
    EnsembleSiteCriterion(measure, "bound", minimum=1, minimum_coverage=1)
    for measure in ("availability", "simultaneous")
)
PATHS = {"first": (0, 1, 3, 4), "second": (0, 2, 3, 4), "relay": (3, 4)}
FULL = ((0, 1), (1, 3), (0, 2), (2, 3), (3, 4))
RELAY = ((3, 4),)


def _reference(case_id, expected, group="controls"):
    return EnsembleSitePanelReference(
        case_id,
        group,
        "site",
        EnsembleSiteObjective("bound", CRITERIA),
        expected,
        "frozen reference",
        "criterion assessment",
    )


def _observation(
    contacts, *, known=None, available=True, paths=PATHS, relay=("relay",)
):
    routes = compare_ensemble_routes(
        {
            "bound": RouteContactEnsemble(
                RECEPTOR,
                (0, 1, 2, 3, 4),
                (RouteContactFrame(7, contacts, observed_atoms=known),),
                "analytic contacts",
                "one unit weight",
            )
        },
        reference=RECEPTOR,
        routes=paths,
        route_families={
            "full": RouteFamily(("first", "second")),
            "relay": RouteFamily(relay),
        },
    )
    return EnsembleSitePanelObservation(
        routes,
        EnsembleSiteCandidate(
            "site",
            "observed pocket",
            "full",
            {
                "bound": SiteFrameAvailability(
                    RECEPTOR, {7: available}, "analytic observations"
                )
            },
        ),
    )


def test_paired_relay_panel_separates_lost_upstream_support_from_lost_observations():
    references = (
        _reference("complete", "meets"),
        _reference("severed", "fails"),
        _reference("withheld", "meets"),
        _reference("unresolved reference", "unresolved"),
        _reference("inaccessible", "fails", "geometry"),
        _reference("failed", "meets", "missing"),
        _reference("not run", "fails", "missing"),
    )
    failure = DesignDecisionExecutionFailure("provider input unavailable")
    observations = {
        "complete": _observation(FULL),
        "severed": _observation(RELAY),
        "withheld": _observation(RELAY, known=(3, 4)),
        "unresolved reference": _observation(RELAY, known=(3, 4)),
        "inaccessible": _observation(FULL, available=False),
        "failed": failure,
    }
    panel = evaluate_ensemble_site_relay_panel(
        references, observations=observations, relay_family="relay"
    )
    assert [
        (row.joint, row.relay_only, row.accessibility_only) for row in panel.cases
    ] == [
        ("meets", "meets", "meets"),
        ("fails", "meets", "meets"),
        ("unresolved", "meets", "meets"),
        ("unresolved", "meets", "meets"),
        ("fails", "fails", "fails"),
        ("execution_failed", "execution_failed", "execution_failed"),
        ("not_run", "not_run", "not_run"),
    ]
    assert panel.cases[5].selection.failure is failure
    withheld = panel.cases[2]
    assert withheld.selection.decision.criteria[1].support_bounds == (0, 1)
    assert withheld.relay_decision.criteria[1].support_bounds == (1, 1)
    assert (
        withheld.relay_decision.criteria[0] == withheld.selection.decision.criteria[0]
    )
    assert panel.groups["controls"].joint.resolved_reference_coverage == pytest.approx(
        2 / 3
    )
    assert panel.groups["controls"].relay_only.resolved_reference_coverage == 1
    assert panel.groups["controls"].joint_vs_relay.only_joint_correct == 1
    assert panel.groups["controls"].joint_vs_relay.only_relay_called == 1
    assert panel.accessible_summary.joint.resolved_references == 3
    assert panel.overall.joint.resolved_references == 6


@pytest.mark.parametrize(
    "paths, relay, label, error",
    [
        (PATHS, ("first",), "relay", "one direct edge"),
        ({**PATHS, "relay": (0, 1)}, ("relay",), "relay", "every complete route"),
        (PATHS, ("relay",), "missing", "declared relay family"),
    ],
)
def test_relay_panel_rejects_controls_that_do_not_isolate_a_shared_edge(
    paths, relay, label, error
):
    with pytest.raises(ValueError, match=error):
        evaluate_ensemble_site_relay_panel(
            (_reference("case", "meets"),),
            observations={"case": _observation(FULL, paths=paths, relay=relay)},
            relay_family=label,
        )


def test_single_edge_family_retains_original_frame_indices_and_coverage():
    data = _observation(RELAY, known=(3, 4))
    family = data.comparison.route_families["relay"].ensembles["bound"]
    assert family.any_route == family.exactly_one_route
    assert family.any_route.support_bounds == (1, 1)
    assert family.multiple_routes.support_bounds == (0, 0)
    assert family.patterns[0].structure_indices == (7,)
    assert family.patterns[0].routes == ("relay",)
    with pytest.raises(ValueError, match="distinct named routes"):
        compare_ensemble_routes(
            {
                "bound": RouteContactEnsemble(
                    RECEPTOR, (0, 1, 2, 3, 4), (), "contacts", "weights"
                )
            },
            reference=RECEPTOR,
            routes=PATHS,
            route_families={"empty": RouteFamily(())},
        )
