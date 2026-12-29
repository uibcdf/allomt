"""Analytical and identity controls for pair-specific contact currents."""

import json
from collections import defaultdict
from dataclasses import asdict, replace
from itertools import combinations
from math import exp, nan
from pathlib import Path
from types import SimpleNamespace

import pytest

import allomt

FLOW = "doi:10.1021/acs.jctc.8b01197"


@pytest.fixture
def example(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import check_communication_flow

    return check_communication_flow


def _flow(model, backend, source=0, target=4, reference=None, threshold=0):
    return allomt.assess_communication_flow(
        model,
        reference=reference or model.receptor,
        source_atom=source,
        target_atom=target,
        min_abs_correlation=threshold,
        graph_backend=pytest.importorskip("networkx"),
        array_backend=backend,
    )


def test_product_and_current_favor_different_branches(example):
    pytest.importorskip("networkx")
    pytest.importorskip("numpy")
    paths, flow, unit = example.run()
    assert paths.configurations[0].paths == ((0, 1, 3, 4), (0, 2, 3, 4))
    assert [exp(-r.evidence[0].cost) for r in paths.routes] == pytest.approx(
        [0.162, 0.15]
    )
    assert flow.connected and flow.max_balance_error < 1e-14
    assert flow.edge_currents == pytest.approx(
        {(0, 1): 9 / 19, (1, 3): 9 / 19, (0, 2): 10 / 19, (2, 3): 10 / 19, (3, 4): 1}
    )
    assert flow.intermediate_currents == pytest.approx({1: 9 / 19, 2: 10 / 19, 3: 1})
    assert unit.intermediate_currents == pytest.approx({1: 0.5, 2: 0.5, 3: 1})
    assert unit.edge_currents[3, 4] == pytest.approx(1)
    assert flow.attribution["status"] == "offline"
    json.dumps(asdict(flow), allow_nan=False)


def test_direct_contact_and_series_branch_on_unit_triangle():
    # Exercise the matrix construction even in the standalone test profile.
    def solve(matrix, rhs):
        assert matrix == {(0, 0): 2, (0, 1): -1, (1, 0): -1, (1, 1): 2}
        assert rhs == {0: 1}
        return 2 / 3, 1 / 3

    backend = SimpleNamespace(
        zeros=lambda shape: defaultdict(float), linalg=SimpleNamespace(solve=solve)
    )
    ref = allomt.ReceptorContext("triangle", "unit weights", (0, 1, 2))
    model = allomt.CommunicationModel(
        ref, (0, 1, 2), ((0, 1), (2, 0), (1, 2)), ((1,) * 3,) * 3, "unit triangle"
    )
    flow = _flow(model, backend, target=2)
    assert flow.edge_currents == pytest.approx(
        {(0, 2): 2 / 3, (0, 1): 1 / 3, (1, 2): 1 / 3}
    )
    assert flow.intermediate_currents == pytest.approx({1: 1 / 3})
    assert [
        item["title"]
        for item in flow.attribution["references"]
        if item["type"] == "software"
    ] == ["NetworkX"]


def test_all_pairs_agree_with_full_pseudoinverse_on_cross_linked_branches(example):
    np = pytest.importorskip("numpy")
    model = example.control()
    model = replace(model, contacts=(*model.contacts, (1, 2), (2, 4)))
    adjacency = np.zeros((5, 5))
    for i, j in model.contacts:
        adjacency[i, j] = adjacency[j, i] = abs(model.correlations[i][j])
    inverse = np.linalg.pinv(np.diag(adjacency.sum(axis=1)) - adjacency)
    for source, target in combinations(model.node_atoms, 2):
        v = inverse[:, source] - inverse[:, target]
        expected = {
            (i, j): adjacency[i, j] * abs(v[i] - v[j]) for i, j in model.contacts
        }
        flow = _flow(model, np, source, target)
        assert flow.edge_currents == pytest.approx(expected, rel=1e-12, abs=1e-14)


def test_reverse_pair_and_reorder_mapped_axis_with_signed_contacts(example):
    np = pytest.importorskip("numpy")
    original = example.control()
    order = (3, 2, 4, 1, 0)
    positions = {atom: i for i, atom in enumerate(order)}
    matrix = np.array(original.correlations)[np.ix_(order, order)]
    matrix[positions[1], :] *= -1
    matrix[:, positions[1]] *= -1
    model = allomt.CommunicationModel(
        allomt.ReceptorContext("reordered", "model", (5, 6, 7, 8, 9)),
        tuple(range(5)),
        tuple((positions[b], positions[a]) for a, b in reversed(original.contacts)),
        matrix,
        "reordered model with sign reversal",
        reference_atoms=order,
    )
    flow = _flow(model, np, source=4, target=0, reference=original.receptor)
    assert (flow.source_atom, flow.target_atom) == (4, 0)
    assert flow.model_receptor == model.receptor and flow.receptor == original.receptor
    assert flow.provenance == model.provenance and dict(flow.atom_map) == positions
    assert flow.contacts[0].atoms == (0, 1)
    assert flow.contacts[0].correlation == -0.9
    assert flow.edge_currents == pytest.approx(_flow(original, np).edge_currents)
    with pytest.raises(ValueError, match="correspondence"):
        _flow(replace(model, reference_atoms=None), np, reference=original.receptor)


def test_filtering_keeps_real_zeros_distinct_from_omissions(example):
    np = pytest.importorskip("numpy")
    model = example.control()
    # Lose 1-3 but keep endpoints of both 0.5 contacts. 0-1 is a dead end.
    flow = _flow(model, np, threshold=0.5)
    assert flow.min_abs_correlation == 0.5
    assert flow.edge_currents == pytest.approx(
        {(0, 1): 0, (0, 2): 1, (2, 3): 1, (3, 4): 1}
    )
    assert flow.intermediate_currents == pytest.approx({1: 0, 2: 1, 3: 1})
    assert flow.contacts[2].status == "below_threshold" and flow.currents[2] is None
    matrix = np.array(model.correlations)
    matrix[0, 1] = matrix[1, 0] = nan
    matrix[1, 3] = matrix[3, 1] = 0
    masked = _flow(replace(model, correlations=matrix), np)
    assert masked.source_component == (0, 2, 3, 4)
    assert masked.contacts[0].status == "undefined_correlation"
    assert masked.contacts[2].status == "below_threshold"
    assert 1 not in masked.intermediate_currents
    json.dumps(asdict(masked), allow_nan=False)


def test_ignore_remote_component_and_rescale_tiny_weights(example):
    np = pytest.importorskip("numpy")
    model = example.control()
    contacts = ((0, 1), (2, 3))
    matrix = np.array(model.correlations)
    matrix[0, 1] = matrix[1, 0] = 1e-315
    flow = _flow(replace(model, contacts=contacts, correlations=matrix), np, target=1)
    assert flow.source_component == (0, 1)
    assert flow.currents == (1, None)
    assert flow.contacts[1].status == "eligible"
    assert flow.edge_currents == {(0, 1): 1}
    assert flow.intermediate_currents == {}


def test_disconnected_pair_skips_solve_and_array_credit(example):
    flow = _flow(example.control(), object(), threshold=0.6)
    assert flow.source_component == (0, 1)
    assert not flow.connected and flow.max_balance_error is None
    assert flow.edge_currents is flow.intermediate_currents is flow.currents is None
    assert len(flow.contacts) == 5
    assert [item["roles"] for item in flow.attribution["uses"]] == [
        ["scientific_criterion"],
        ["executed_software"],
    ]
    assert flow.attribution["references"][1]["title"] == "NetworkX"


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"source": 4}, "distinct"),
        ({"source": False}, "integer"),
        ({"target": 5}, "distinct atoms"),
        ({"threshold": True}, "finite number"),
        ({"threshold": 1.1}, "between zero and one"),
    ],
)
def test_invalid_pair_or_threshold(example, kwargs, message):
    with pytest.raises(ValueError, match=message):
        _flow(example.control(), None, **kwargs)


def test_endpoints_require_exact_representatives_and_model_provenance(example):
    model = example.control()
    ref = replace(model.receptor, atom_groups=(0, 1, 2, 3, 4, 4))
    with pytest.raises(ValueError, match="mapped reference node"):
        _flow(replace(model, receptor=ref), None, target=5)
    with pytest.raises(ValueError, match="provenance"):
        _flow(replace(model, provenance=" "), None)


@pytest.mark.parametrize("value, message", [(nan, "nonfinite"), (0, "conserve")])
def test_invalid_solve_fails_without_credit(example, value, message, monkeypatch):
    import allomt.communication_flow as module

    backend = SimpleNamespace(
        zeros=lambda shape: defaultdict(float),
        linalg=SimpleNamespace(solve=lambda matrix, rhs: [value] * 4),
    )
    monkeypatch.setattr(
        module, "record", lambda *a, **kw: pytest.fail("unexpected credit")
    )
    with pytest.raises(ArithmeticError, match=message):
        _flow(example.control(), backend)


def test_ackredit_isolates_flow_route_and_disconnected_calculations(example):
    ackredit = pytest.importorskip("ackredit")
    np = pytest.importorskip("numpy")
    nx = pytest.importorskip("networkx")
    graph = f"software:networkx:{nx.__version__}"
    array = f"software:numpy:{np.__version__}"
    with ackredit.session("caller"), allomt.attribution():
        paths, flow, unit = example.run()
        disconnected = _flow(example.control(), np, threshold=1)
        combined = ackredit.get_attribution().report("bibtex")
    for result, expected in (
        (flow, {FLOW, graph, array}),
        (unit, {FLOW, graph, array}),
        (paths, {"doi:10.1073/pnas.0810961106", "doi:10.1021/ct4008603", graph}),
        (disconnected, {FLOW, graph}),
    ):
        payload = json.loads(json.dumps(result.attribution))
        assert payload["status"] == "recorded"
        assert {r["id"] for r in payload["ackredit"]["items"]} == expected
        assert {r["id"] for r in payload["references"]} == expected
        for use in payload["uses"]:
            role = (
                "executed_software"
                if use["item_id"].startswith("software:")
                else "scientific_criterion"
            )
            assert use["roles"] == [role]
    restored = ackredit.Attribution.from_dict(flow.attribution["ackredit"])
    assert FLOW in restored.report("bibtex")
    assert combined.count("@article{") == 3 and combined.count("@misc{") == 2
