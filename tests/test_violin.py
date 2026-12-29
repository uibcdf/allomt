"""Control the interpretation of communities on physical node axes."""

import os
from dataclasses import replace
from itertools import combinations, pairwise
from math import fsum
from pathlib import Path

import pytest

import allomt

nx = pytest.importorskip("networkx")


@pytest.fixture
def example(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import compare_violin_communities

    return compare_violin_communities


def _model(values, groups=None):
    nodes = tuple(range(len(values) + 1))
    receptor = allomt.ReceptorContext("chain", "A", groups or nodes)
    edges = dict(zip(pairwise(nodes), values, strict=True))
    matrix = tuple(
        tuple(1 if a == b else edges.get((min(a, b), max(a, b)), 0) for b in nodes)
        for a in nodes
    )
    return allomt.CommunicationModel(receptor, nodes, tuple(edges), matrix, "chain")


def _run(first, **kwargs):
    return allomt.compare_violin_communities(
        {"a": first}, reference=first.receptor, graph_backend=nx, **kwargs
    )


def _check_modularity(levels, edges):
    # Evaluate the internal edge fraction and degree fraction directly,
    # retaining every original contact even after the graph splits.
    total = fsum(edges.values())
    for level in levels:
        q = 0
        for group in level.communities:
            internal = fsum(
                s for (a, b), s in edges.items() if a in group and b in group
            )
            degree = fsum(s for pair, s in edges.items() for a in pair if a in group)
            q += internal / total - (degree / (2 * total)) ** 2
        assert level.modularity == pytest.approx(q, abs=1e-12)


def test_recompute_at_every_removal_and_score_on_original_contacts(example):
    before, after, _ = example.controls().configurations
    weighted = before.weighted
    assert weighted.selected.communities == ((0, 1, 2), (3, 4, 5))
    assert weighted.selected.modularity == pytest.approx(0.4677420545691281)
    assert weighted.selected.removed_edges == 9
    assert [len(level.communities) for level in weighted.levels] == list(range(1, 7))
    cross = tuple((a, b) for a in range(3) for b in range(3, 6))
    # Each cut transfers the nine shortest paths to the next strongest
    # edge. Only the first carries the nine paths in the original graph.
    assert weighted.removals[:9] == tuple(
        allomt.CommunityRemoval(e, 9, 1) for e in cross
    )
    assert weighted.links == (allomt.CommunityLink((0, 1), cross, 9),)
    assert len(weighted.removals) == len(before.contacts) == 15
    assert weighted.boundary_atoms == after.weighted.boundary_atoms == tuple(range(6))
    assert weighted.bridging_groups == (13,)
    assert after.weighted.bridging_groups == ()
    assert after.weighted.selected.communities == ((0, 2, 3), (1, 4, 5))
    assert before.contact_only == after.contact_only
    assert before.contact_only.selected.communities == (tuple(range(6)),)
    assert before.contact_only.links == ()
    assert before.against_contacts.gained_bridges == (13,)
    for row in (before, after):
        _check_modularity(
            row.weighted.levels, {s.atoms: abs(s.correlation) for s in row.contacts}
        )
        _check_modularity(row.contact_only.levels, {s.atoms: 1 for s in row.contacts})


def test_controlled_redistribution_and_tie_sensitivity(example):
    first = example.controls()
    last = example.controls("last")
    assert first.changes("before", "after") == allomt.CommunityChange(
        15,
        ((0, 3), (1, 4), (1, 5), (2, 3)),
        ((0, 1), (1, 2), (3, 4), (3, 5)),
        (),
        (),
        (),
        (13,),
    )
    assert last.changes("before", "after") == first.changes("before", "after")
    assert first.changes("after", "before").gained_bridges == (13,)
    assert first.changes(
        "before", "after", contact_only=True
    ) == allomt.CommunityChange(15, (), (), (), (), (), ())
    a, b = first.configurations[-1].weighted, last.configurations[-1].weighted
    assert a.removals[0] == allomt.CommunityRemoval((0, 1), 1, 15)
    assert b.removals[0] == allomt.CommunityRemoval((4, 5), 1, 15)
    assert a.selected.modularity == pytest.approx(b.selected.modularity)
    assert a.selected.communities == ((0,), (1,), (2,), (3, 4, 5))
    assert b.selected.communities == ((0, 1, 2), (3,), (4,), (5,))
    with pytest.raises(KeyError):
        first.changes("absent", "after")
    with pytest.raises(TypeError, match="boolean"):
        first.changes("after", "before", contact_only="yes")


def test_disconnection_is_not_a_community_or_bridge_change():
    chain = _model((0.8, -0.2, 0.8), (1, 2, 2, 3))
    broken = replace(chain, contacts=((0, 1), (2, 3)))
    result = allomt.compare_violin_communities(
        {"intact": chain, "broken": broken},
        reference=chain.receptor,
        graph_backend=nx,
        backbone_sidechains=((1, 2),),
    )
    intact, cut = result.configurations
    assert intact.weighted.selected.communities == cut.weighted.selected.communities
    assert intact.weighted.bridging_groups == (2,)
    assert cut.weighted.unresolved_groups == (2,)
    change = result.changes("intact", "broken")
    assert change.lost_support == ((0, 2), (0, 3), (1, 2), (1, 3))
    assert change.comparable_pairs == 2
    assert change.lost_bridges == change.separated == ()
    reverse = result.changes("broken", "intact")
    assert reverse.gained_support == change.lost_support
    assert reverse.gained_bridges == reverse.joined == ()


def test_contact_control_retains_exclusions_and_isolates():
    first = _model((-1.0, 0, 0.2, float("nan"), 0.5))
    row = _run(first, min_abs_correlation=0.5).configurations[0]
    assert [s.status for s in row.contacts] == [
        "eligible",
        "below_threshold",
        "below_threshold",
        "undefined_correlation",
        "eligible",
    ]
    assert row.contacts[0].correlation == -1 and row.contacts[0].cost == 0
    assert row.contacts[3].correlation is None
    assert row.weighted.levels[0].communities == ((0, 1), (2,), (3,), (4, 5))
    assert len(row.contact_only.removals) == 5
    assert len(row.against_contacts.lost_support) == 13
    assert row.against_contacts.comparable_pairs == 2
    assert row.weighted.bridging_groups == row.weighted.unresolved_groups == ()
    assert _run(_model((1e-200,))).configurations[0].weighted.selected.modularity == 0


@pytest.mark.parametrize("bad", [True, "1"])
def test_violin_rejects_contact_masks_and_text_as_correlations(bad):
    with pytest.raises(ValueError, match="correlation"):
        _run(_model((bad,)))


def test_violin_accepts_numeric_array_correlations():
    np = pytest.importorskip("numpy")
    result = _run(_model((np.float32(-0.5), np.int64(1))))
    assert [s.correlation for s in result.configurations[0].contacts] == [-0.5, 1]
    with pytest.raises(ValueError, match="correlation"):
        _run(_model((np.bool_(True),)))


def test_perfect_correlation_cycle_has_finite_equal_shortest_paths():
    model = _model((1, 1, 1))
    cycle = replace(
        model,
        contacts=(*model.contacts, (3, 0), (0, 1)),
        correlations=((1.0,) * 4,) * 4,
    )
    row = _run(cycle).configurations[0]
    assert row.weighted == row.contact_only
    assert row.weighted.removals[0] == allomt.CommunityRemoval((0, 1), 2, 4)
    assert row.weighted.removals[1] == allomt.CommunityRemoval((2, 3), 4, 1)
    assert row.weighted.levels[0].modularity == row.weighted.levels[1].modularity == 0
    assert row.weighted.selected_index == 0
    assert len(row.contacts) == 4


def test_reference_group_identity_survives_axis_permutation_and_sign_reversal():
    chain = _model((0.8, -0.2, 0.8), (1, 2, 2, 3))
    other = allomt.ReceptorContext("reordered", "B", (10, 30, 20, 20, None))
    aligned = (2, 0, 3, 1)
    atoms = (3, 0, 1, 2)
    index = dict(zip(aligned, atoms, strict=True))
    moved = allomt.CommunicationModel(
        other,
        atoms,
        tuple((index[b], index[a]) for a, b in reversed(chain.contacts)),
        tuple(tuple(abs(chain.correlations[a][b]) for b in aligned) for a in aligned),
        "permuted and positive",
        aligned,
    )
    result = allomt.compare_violin_communities(
        {"start": chain, "end": moved},
        reference=chain.receptor,
        graph_backend=nx,
        backbone_sidechains=((2, 1),),
    )
    a, b = result.configurations
    assert b.atom_map == ((0, 0), (1, 2), (2, 3), (3, 1))
    assert b.receptor == other
    assert b.provenance == moved.provenance
    assert a.contacts[1].correlation == -b.contacts[1].correlation
    assert a.weighted == b.weighted
    assert b.weighted.bridging_groups == (2,)
    assert result.backbone_sidechains == ((2, 1),)
    assert result.changes("start", "end") == allomt.CommunityChange(
        6, (), (), (), (), (), ()
    )


@pytest.mark.parametrize("groups", [(7, 8, 9, 10), (7, 7, 8, 8), (7, 8, 8, None)])
def test_reject_split_merged_or_missing_residue_groups(groups):
    chain = _model((0.8, 0.2, 0.8), (1, 2, 2, 3))
    other = replace(
        chain,
        receptor=allomt.ReceptorContext("other", "A", groups),
        reference_atoms=chain.node_atoms,
    )
    with pytest.raises(ValueError, match="group"):
        allomt.compare_violin_communities(
            {"other": other},
            reference=chain.receptor,
            graph_backend=nx,
            backbone_sidechains=((1, 2),),
        )


@pytest.mark.parametrize(
    "pairs",
    [(), ((1, 3),), ((1, 2), (2, 1)), ((1, 1),), ((1,),), ((0, 1, 2),), ({1, 2},)],
)
def test_require_explicit_same_group_representatives(pairs):
    with pytest.raises((ValueError, TypeError), match="pair|ordered|distinct"):
        _run(_model((0.8, 0.2, 0.8), (1, 2, 2, 3)), backbone_sidechains=pairs)


def test_reject_incompatible_axes_and_missing_provenance():
    chain = _model((0.3, 0.6))
    with pytest.raises(ValueError, match="same aligned"):
        allomt.compare_violin_communities(
            {"a": chain, "b": replace(chain, node_atoms=(0, 1))},
            reference=chain.receptor,
            graph_backend=nx,
        )
    with pytest.raises(ValueError, match="at least one"):
        allomt.compare_violin_communities(
            {}, reference=chain.receptor, graph_backend=nx
        )
    with pytest.raises(TypeError, match="ordered"):
        _run(replace(chain, node_atoms={0, 1, 2}))
    with pytest.raises(ValueError, match="provenance"):
        _run(replace(chain, provenance=" "))
    with pytest.raises(ValueError, match="tie_break"):
        _run(chain, tie_break="random")
    with pytest.raises(ValueError, match="min_abs_correlation"):
        _run(chain, min_abs_correlation=-0.1)
    with pytest.raises(ValueError, match="symmetric"):
        _run(replace(_model((1,)), correlations=((1, 0.3), (0.2, 1))))


def _ids(items):
    return {item["id"] for item in items}


def test_credit_only_for_applied_criteria_and_backend(example):
    ackredit = pytest.importorskip("ackredit")
    base = {"doi:10.1063/5.0138175", f"software:networkx:{nx.__version__}"}
    splits = {
        "doi:10.1073/pnas.122653799",
        "doi:10.1016/j.socnet.2007.11.001",
        "doi:10.1103/physreve.69.026113",
    }
    weights = {"doi:10.1073/pnas.0810961106", "doi:10.1103/physreve.70.056131"}
    dual = {"doi:10.1073/pnas.1418402111"}
    offline = example.controls()
    assert offline.attribution["status"] == "offline"
    with (
        ackredit.session("communities"),
        allomt.attribution(),
        ackredit.capture("maps") as run,
    ):
        empty = _run(replace(_model((0.5,)), contacts=()))
        control = _run(_model((0.0,)))
        single = _run(_model((0.5,)))
        paired = example.controls()
    assert empty.configurations[0].weighted.selected == allomt.CommunityLevel(
        0, ((0,), (1,)), None
    )
    assert control.configurations[0].weighted.selected.modularity is None
    for result, expected in (
        (empty, base),
        (control, base | splits),
        (single, base | splits | weights),
        (paired, base | splits | weights | dual),
    ):
        assert result.attribution["status"] == "recorded"
        assert _ids(result.attribution["ackredit"]["items"]) == expected
        assert (
            result.attribution["ackredit"]["items"] == result.attribution["references"]
        )
    assert paired == offline
    assert _ids(run.attribution.to_dict()["items"]) == base | splits | weights | dual
    assert "Madan" in run.attribution.report("bibtex")


def test_saved_villin_cutoff_sensitivity_and_provider_credit(example):
    path = os.getenv("ALLOMT_VILLIN_H5")
    if not path:
        pytest.skip("Set ALLOMT_VILLIN_H5 to the pinned MolSysMT villin trajectory")
    import ackredit
    import elastnetmt

    with (
        ackredit.session("villin"),
        allomt.attribution(),
        elastnetmt.attribution(),
        ackredit.capture("model") as run,
    ):
        _, (result, last) = example.run(Path(path), "both", recording=True)
    seven, eight = result.configurations
    assert seven.atom_map == eight.atom_map
    assert len(seven.atom_map) == 36
    assert result.backbone_sidechains == ()
    for row, edges, q, baseline in (
        (seven, 122, 0.54256801, 0.52972991),
        (eight, 143, 0.4966327, 0.45398308),
    ):
        assert len(row.contacts) == edges
        assert len(row.weighted.selected.communities) == 5
        assert len(row.contact_only.selected.communities) == 4
        assert row.weighted.selected.modularity == pytest.approx(q)
        assert row.contact_only.selected.modularity == pytest.approx(baseline)
        assert row.weighted.boundary_atoms
        assert row.weighted.bridging_groups == ()
    for contact_only, joined, separated, shared in (
        (False, 25, 21, (15, 11, 2)),
        (True, 36, 15, (36, 15, 0)),
    ):
        change = result.changes(seven.label, eight.label, contact_only=contact_only)
        reverse_order = last.changes(
            seven.label, eight.label, contact_only=contact_only
        )
        assert example.agreement(change, reverse_order) == shared
        assert change.comparable_pairs == len(tuple(combinations(range(36), 2)))
        assert (len(change.joined), len(change.separated)) == (joined, separated)
    contrast = last.changes(seven.label, eight.label)
    assert (len(contrast.joined), len(contrast.separated)) == (51, 38)
    gnm = "doi:10.1016/s1359-0278(97)00024-2"
    assert gnm in {i.lower() for i in _ids(run.attribution.to_dict()["items"])}
    local = _ids(result.attribution["ackredit"]["items"])
    assert "doi:10.1073/pnas.1418402111" not in local
    assert gnm not in {i.lower() for i in local}
