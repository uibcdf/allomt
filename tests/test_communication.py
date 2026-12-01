from dataclasses import replace
from math import log

import pytest

from allomt import CommunicationModel, ReceptorContext, compare_communication_routes


def _matrix(order, strengths):
    return tuple(
        tuple(
            1.0 if a == b else strengths.get(tuple(sorted((a, b))), 0.0) for b in order
        )
        for a in order
    )


@pytest.fixture
def branched_case():
    reference = ReceptorContext("branched system", "A", (0, 1, 2, 3, 0, 4))
    member = ReceptorContext(
        "reordered system", "A", (10, 11, 12, 13), structure_index=1
    )
    nodes = (0, 1, 2, 3)
    contacts = ((0, 1), (1, 3), (0, 2), (2, 3))
    strengths = dict(zip(contacts, (-0.9, 0.9, -0.8, 0.8), strict=True))
    first = CommunicationModel(
        reference, nodes, contacts, _matrix(nodes, strengths), "first dynamics model"
    )
    aligned = (2, 0, 3, 1)
    second = CommunicationModel(
        member,
        nodes,
        tuple((aligned.index(a), aligned.index(b)) for a, b in contacts),
        _matrix(aligned, strengths | {(0, 1): 0.6, (1, 3): 0.6}),
        "second dynamics model",
        reference_atoms=aligned,
    )
    return {
        "first": first,
        "reordered": second,
        "missing contact": replace(first, contacts=contacts[1:]),
        "undefined correlation": replace(
            first, correlations=_matrix(nodes, strengths | {(0, 1): float("nan")})
        ),
        "below threshold": replace(
            first, correlations=_matrix(nodes, strengths | {(0, 1): 0.2})
        ),
    }, dict(
        reference=reference,
        site_id="candidate",
        site_atoms=(4,),
        functional_atoms=(3, 5),
        max_paths=1,
        min_abs_correlation=0.3,
    )


def test_competing_routes_are_evaluated_even_when_outside_retained_paths(branched_case):
    nx = pytest.importorskip("networkx")
    models, options = branched_case
    analysis = compare_communication_routes(models, graph_backend=nx, **options)
    robust, competing = analysis.routes

    assert analysis.source_nodes == (0,)
    assert analysis.receiver_nodes == (3,)
    assert analysis.unmapped_functional_atoms == (5,)
    assert analysis.configurations[1].atom_map == ((0, 1), (1, 3), (2, 0), (3, 2))
    assert robust.atoms == robust.groups == (0, 2, 3)
    assert robust.supported_in == tuple(models)
    assert robust.evidence[0].rank is None
    assert robust.evidence[0].cost == pytest.approx(-2 * log(0.8))
    assert robust.evidence[0].steps[0].correlation == -0.8
    assert competing.atoms == (0, 1, 3)
    assert competing.supported_in == ("first", "reordered")
    assert competing.evidence[0].rank == 1
    assert competing.evidence[1].rank is None
    assert competing.evidence[2].steps[0].status == "missing_contact"
    assert competing.evidence[3].steps[0].status == "undefined_correlation"
    assert competing.evidence[4].steps[0].status == "below_threshold"

    mask_robust, mask_competing = analysis.perturbations
    assert (mask_robust.group, mask_competing.group) == (2, 1)
    assert [row.after_path for row in mask_robust.outcomes] == [competing.atoms] * 2
    assert [row.after_path for row in mask_competing.outcomes] == [robust.atoms] * 2
    assert mask_robust.outcomes[1].before_path == robust.atoms
    assert mask_robust.outcomes[1].after_cost > mask_robust.outcomes[1].before_cost


def test_disconnected_model_has_no_ranked_route(branched_case):
    nx = pytest.importorskip("networkx")
    models, options = branched_case
    disconnected = replace(models["first"], contacts=())
    analysis = compare_communication_routes(
        {"disconnected": disconnected}, graph_backend=nx, **options
    )
    assert (
        analysis.configurations[0].paths
        == analysis.routes
        == analysis.perturbations
        == ()
    )


def test_cross_model_mask_can_disconnect_a_single_retained_route(branched_case):
    nx = pytest.importorskip("networkx")
    models, options = branched_case
    first = replace(models["first"], contacts=((0, 1), (1, 3)))
    result = compare_communication_routes(
        {"first": first}, graph_backend=nx, **options, mask_across_configurations=True
    )
    mask = result.perturbations[0]
    assert mask.atom == 1
    assert mask.alternative_route is None
    assert mask.outcomes[0].before_path == (0, 1, 3)
    assert mask.outcomes[0].after_path is None


def test_multiple_site_nodes_are_route_endpoints_without_internal_shortcuts(
    branched_case,
):
    nx = pytest.importorskip("networkx")
    models, options = branched_case
    options.update(site_atoms=(0, 1), max_paths=3)
    analysis = compare_communication_routes(
        {"first": models["first"]}, graph_backend=nx, **options
    )
    assert analysis.configurations[0].paths == ((1, 3), (0, 2, 3))


def test_different_structure_requires_explicit_correspondence(branched_case):
    models, options = branched_case
    models["reordered"] = replace(models["reordered"], reference_atoms=None)
    with pytest.raises(ValueError, match="reference atom correspondence"):
        compare_communication_routes(models, graph_backend=None, **options)


def test_projected_endpoint_overlap_is_rejected(branched_case):
    models, options = branched_case
    options["functional_atoms"] = (0,)
    with pytest.raises(ValueError, match="disjoint after projection"):
        compare_communication_routes(models, graph_backend=None, **options)


def test_asymmetric_edge_evidence_is_rejected(branched_case):
    models, options = branched_case
    model = models["first"]
    rows = [list(row) for row in model.correlations]
    rows[0][1] = 0.9
    models["first"] = replace(model, correlations=rows)
    with pytest.raises(ValueError, match="symmetric"):
        compare_communication_routes(models, graph_backend=None, **options)
