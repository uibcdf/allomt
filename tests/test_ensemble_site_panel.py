from dataclasses import replace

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
    evaluate_ensemble_site_panel,
    select_ensemble_sites,
)

RECEPTOR = ReceptorContext("analytic receptor", "A", (0, 1, 2))
ACCESS = EnsembleSiteCriterion(
    "availability", "preferred", minimum=0.5, minimum_coverage=1
)
JOINT = replace(ACCESS, measure="simultaneous")
OBJECTIVE = EnsembleSiteObjective("preferred", (ACCESS, JOINT))


def _reference(case_id, expected, group="controls"):
    return EnsembleSitePanelReference(
        case_id,
        group,
        "site",
        OBJECTIVE,
        expected,
        "reference experiment",
        "declared response",
    )


def _observation(availability, *, missing_route=False):
    second = RouteContactFrame(7, (), observed_atoms=() if missing_route else None)
    routes = compare_ensemble_routes(
        {
            "preferred": RouteContactEnsemble(
                RECEPTOR,
                (0, 1, 2),
                (RouteContactFrame(2, ((0, 1), (1, 2))), second),
                "analytic contacts",
                "equal weights",
            )
        },
        reference=RECEPTOR,
        routes={"via one": (0, 1, 2), "direct": (0, 2)},
        route_families={"paths": RouteFamily(("via one", "direct"))},
    )
    site = EnsembleSiteCandidate(
        "site",
        "observed footprint",
        "paths",
        {
            "preferred": SiteFrameAvailability(
                RECEPTOR, availability, "observed geometry"
            )
        },
    )
    return EnsembleSitePanelObservation(routes, site)


def test_panel_compares_identical_accessibility_observations_and_retains_abstentions():
    references = [
        _reference("together", "meets"),
        _reference("separate", "fails"),
        _reference("withheld", "unresolved"),
        _reference("attempted", "meets", "records"),
        _reference("missing", "fails", "records"),
    ]
    observations = {
        "together": _observation({2: True, 7: False}),
        "separate": _observation({2: False, 7: True}),
        "withheld": _observation({2: False, 7: True}, missing_route=True),
        "attempted": DesignDecisionExecutionFailure("provider output unavailable"),
    }
    panel = evaluate_ensemble_site_panel(references, observations=observations)

    assert [(row.joint, row.accessibility_only) for row in panel.cases] == [
        ("meets", "meets"),
        ("fails", "meets"),
        ("unresolved", "meets"),
        ("execution_failed", "execution_failed"),
        ("not_run", "not_run"),
    ]
    for row in panel.cases[:3]:
        data = observations[row.reference.case_id]
        baseline = select_ensemble_sites(
            data.comparison,
            [data.candidate],
            objective=EnsembleSiteObjective("preferred", (ACCESS,)),
        )
        assert row.accessibility_only == baseline.decisions["site"].status
        assert row.decision.criteria[0] == baseline.decisions["site"].criteria[0]
    assert panel.cases[2].decision.criteria[1].support_bounds == (0, 0.5)
    assert panel.cases[3].failure.reason == "provider output unavailable"
    assert panel.overall.joint.resolved_references == 4
    assert panel.overall.joint.resolved_reference_coverage == 0.5
    assert panel.overall.joint.agreement_among_calls == 1
    assert panel.overall.accessibility_only.agreement_among_calls == 0.5
    assert panel.overall.paired.only_joint_correct == 1
    assert panel.overall.paired.neither_called == 2
    assert panel.groups["controls"].paired.both_called == 2


def test_panel_keeps_a_missing_call_on_a_resolved_reference_in_the_denominator():
    reference = _reference("test", "meets")
    panel = evaluate_ensemble_site_panel(
        (reference,),
        observations={"test": _observation({2: False, 7: True}, missing_route=True)},
    )
    assert panel.overall.joint.calls_on_resolved_references == 0
    assert panel.overall.joint.agreement_among_calls is None
    assert panel.overall.paired.only_accessibility_called == 1


def test_panel_requires_joint_criteria_and_matches_frozen_candidate_id():
    reference = _reference("test", "meets")
    observation = _observation({2: True})
    with pytest.raises(ValueError, match="availability and simultaneous"):
        replace(reference, objective=EnsembleSiteObjective("preferred", (ACCESS,)))
    with pytest.raises(ValueError, match="declared site"):
        evaluate_ensemble_site_panel(
            (replace(reference, candidate_id="other"),),
            observations={"test": observation},
        )
    with pytest.raises(ValueError, match="declared reference case IDs"):
        evaluate_ensemble_site_panel(
            (reference,), observations={"unknown": observation}
        )


def test_accessible_summary_excludes_baseline_rejections_and_missing_runs():
    references = (
        _reference("accessible", "meets"),
        _reference("separate", "fails"),
        _reference("route unknown", "meets"),
        _reference("reference unknown", "unresolved"),
        _reference("inaccessible", "fails"),
        _reference("availability unknown", "fails"),
        _reference("not evaluated", "meets"),
    )
    observations = {
        "accessible": _observation({2: True, 7: False}),
        "separate": _observation({2: False, 7: True}),
        "route unknown": _observation({2: False, 7: True}, missing_route=True),
        "reference unknown": _observation({2: False, 7: True}, missing_route=True),
        "inaccessible": _observation({2: False, 7: False}),
        "availability unknown": _observation({2: None, 7: True}),
    }
    panel = evaluate_ensemble_site_panel(references, observations=observations)
    accessible = panel.accessible_summary

    assert panel.overall.joint.resolved_references == 6
    assert accessible.joint.resolved_references == 3
    assert accessible.joint.calls_on_resolved_references == 2
    assert accessible.joint.resolved_reference_coverage == pytest.approx(2 / 3)
    assert accessible.joint.agreement_among_calls == 1
    assert accessible.accessibility_only.false_selections == 1
    assert accessible.paired.only_joint_correct == 1
    assert accessible.paired.only_accessibility_called == 1
    assert accessible.joint.outcomes[-1].reference == "unresolved"
    assert accessible.joint.outcomes[-1].unresolved == 1

    empty = evaluate_ensemble_site_panel(
        (_reference("not evaluated", "meets"),), observations={}
    ).accessible_summary
    assert empty.joint.resolved_reference_coverage is None
    assert empty.joint.agreement_among_calls is None
