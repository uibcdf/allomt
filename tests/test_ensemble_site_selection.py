from dataclasses import replace
from types import SimpleNamespace

import pytest

from allomt import (
    EnsemblePocketFootprint,
    EnsembleSiteCandidate,
    EnsembleSiteCriterion,
    EnsembleSiteObjective,
    ReceptorContext,
    RouteContactEnsemble,
    RouteContactFrame,
    RouteFamily,
    SiteFrameAvailability,
    capture_ensemble_site_features,
    compare_ensemble_routes,
    generate_site_pharmacophores,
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


def test_provider_handoff_uses_observed_frame_and_original_non_model_atom():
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

    interaction = SimpleNamespace(
        feature_name="aromatic",
        metadata={
            "structure_index": 2,
            "chemical_state": "ionized",
            "atom_indices": [3],
            "source_feature_index": 0,
        },
    )
    native_model = SimpleNamespace(interaction_sites=[interaction])

    def generate(inventory):
        assert inventory is features.inventory
        return {"models": [native_model], "report": {}, "complete": True}

    hypotheses = generate_site_pharmacophores(features, generate=generate)
    assert hypotheses.models == (native_model,)
    interaction.metadata["structure_index"] = 5
    with pytest.raises(ValueError, match="assessed frame"):
        generate_site_pharmacophores(features, generate=generate)
