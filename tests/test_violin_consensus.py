"""Check coassignment against paired controls and explicit run comparisons."""

import os
from collections import Counter
from dataclasses import replace
from itertools import combinations
from pathlib import Path

import pytest

import allomt

CREDITS = {"doi:10.1023/a:1023949509487", "doi:10.1038/srep00336"}


@pytest.fixture(scope="module")
def example():
    pytest.importorskip("networkx")
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
        import assess_violin_consensus

        yield assess_violin_consensus


@pytest.fixture(scope="module")
def panel(example):
    return example.controls()


def _pair(view, atoms):
    return next(p for p in view.pairs if p.atoms == atoms)


def test_matched_axes_and_unanimous_cores(panel):
    assert len(panel.runs) == 8
    assert panel.map_for("before").cores == ((0, 1, 2), (3, 4, 5))
    assert panel.map_for("after").cores == ((0, 2, 3), (1, 4, 5))
    assert panel.map_for("tie sensitive").cores == tuple((i,) for i in range(6))
    for label, expected in (
        ("before", (0, 0, 0)),
        ("tie sensitive", (0, 0, 6)),
        ("setting sensitive", (0, 8, 0)),
        ("replicate sensitive", (8, 0, 0)),
    ):
        view = panel.map_for(label)
        assert len(view.pairs) == 15
        for index, field in enumerate(("by_replicate", "by_setting", "by_tie_break")):
            counts = [getattr(p, field) for p in view.pairs]
            assert sum(s.different > 0 for s in counts) == expected[index]
            assert all(s.possible == s.comparable == 4 for s in counts)
            assert all(s.fraction in {0, 1} for s in counts)
        assert panel.map_for(label, contact_only=True).cores == (tuple(range(6)),)
    pair = _pair(panel.map_for("setting sensitive"), (2, 3))
    assert pair.together == (False, False, True, True) * 2
    assert pair.fraction == pair.bridge_fraction == 0.5
    assert pair.representative_group == 13
    assert _pair(panel.map_for("setting sensitive"), (0, 1)).bridge_fraction is None
    assert all(
        p.supported == len(panel.runs) for view in panel.maps for p in view.pairs
    )


def test_changes_pair_within_each_run_even_when_marginals_agree(panel):
    change = panel.changes("before", "after")
    assert change.joined == ((0, 3), (1, 4), (1, 5), (2, 3))
    assert change.separated == ((0, 1), (1, 2), (3, 4), (3, 5))
    assert len(change.unchanged) == 7
    assert change.lost_bridges == (13,)
    assert panel.changes("after", "before").gained_bridges == (13,)
    assert panel.setting_changes("setting sensitive", "original", "variant") == change
    assert len(panel.changes("before", "after", contact_only=True).unchanged) == 15
    assert panel.against_contacts("before").gained_bridges == (13,)
    assert len(panel.against_contacts("before").separated) == 9
    moved = set(change.joined + change.separated)
    assert set(panel.changes("before", "replicate sensitive").intermittent) == moved
    a, b = "replicate sensitive", "opposite"
    assert [p.fraction for p in panel.map_for(a).pairs] == [
        p.fraction for p in panel.map_for(b).pairs
    ]
    reverse = panel.changes(a, b)
    assert set(reverse.opposed) == moved
    assert not reverse.joined + reverse.separated + reverse.intermittent
    assert not reverse.gained_bridges + reverse.lost_bridges


def test_replication_changes_are_selected_on_discovery_only(panel):
    split = dict(discovery=["A"], validation=["B"])
    same = panel.replication("before", "after", **split)
    assert isinstance(same, allomt.ViolinReplication)
    assert (same.discovery_replicates, same.validation_replicates) == (("A",), ("B",))
    assert (same.before, same.after, same.contact_only) == ("before", "after", False)
    assert same.discovery == same.validation == panel.changes("before", "after")
    assert len(same.candidates) == 8 and same.candidates == same.repeated
    assert same.fraction == 1 and not same.reversed
    reverse = panel.replication("replicate sensitive", "opposite", **split)
    assert reverse.candidates == reverse.reversed == same.candidates
    assert reverse.fraction == 0 and not reverse.repeated
    empty = panel.replication("before", "replicate sensitive", **split)
    assert not empty.candidates and empty.fraction is None
    assert empty.validation == same.discovery
    control = panel.replication("before", "after", contact_only=True, **split)
    assert control.contact_only and not control.candidates
    mixed = panel.replication("before", "setting sensitive", **split)
    assert not mixed.candidates and mixed.discovery.intermittent == same.candidates


@pytest.mark.parametrize(
    "discovery,validation",
    [
        ([], ["A", "B"]),
        (["A"], []),
        (["A"], ["A", "B"]),
        (["A", "A"], ["B"]),
        (["A"], ["unknown"]),
        (["A"], ["B", "C"]),
        ("A", ["B"]),
    ],
)
def test_replicates_cannot_be_reused_or_split_by_setting(panel, discovery, validation):
    with pytest.raises((ValueError, TypeError)):
        panel.replication("before", "after", discovery=discovery, validation=validation)


def test_missing_validation_support_keeps_discovery_denominator(panel):
    # Remove support only in the validation half of the "after" maps.
    view = panel.map_for("after")
    pairs = tuple(
        replace(p, together=(*p.together[:4], None, None, None, None), supported=4)
        if p.atoms == (0, 3)
        else p
        for p in view.pairs
    )
    broken = replace(
        panel,
        maps=tuple(replace(m, pairs=pairs) if m is view else m for m in panel.maps),
    )
    result = broken.replication("before", "after", discovery=["A"], validation=["B"])
    assert result.validation.incomplete == ((0, 3),)
    assert result.fraction == 7 / 8
    assert not result.reversed
    with pytest.raises(ValueError, match="distinct conditions"):
        broken.replication("before", "before", discovery=["A"], validation=["B"])


def test_reading_replication_earns_no_new_method_credit(panel):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("withheld"), allomt.attribution():
        panel.replication("before", "after", discovery=["A"], validation=["B"])
        assert not ackredit.get_attribution().to_dict()["uses"]


def _chain_run(replicate, c, setting="base", threshold=0):
    nx = pytest.importorskip("networkx")
    ref = allomt.ReceptorContext("chain", "A", (1, 2, 2, 3, 4))
    model = allomt.CommunicationModel(
        ref,
        (0, 1, 2, 3, 4),
        ((0, 1), (1, 2), (2, 3)),
        (
            (1, 0.3, 0, 0, 0),
            (0.3, 1, c, 0, 0),
            (0, c, 1, 0.3, 0),
            (0, 0, 0.3, 1, 0),
            (0, 0, 0, 0, 1),
        ),
        f"chain {replicate}",
    )
    return allomt.ViolinRun(
        replicate,
        setting,
        allomt.compare_violin_communities(
            {"chain": model},
            reference=ref,
            graph_backend=nx,
            backbone_sidechains=[(1, 2)],
            min_abs_correlation=threshold,
        ),
    )


def test_incomplete_reachability_and_absent_axes():
    cases = [_chain_run("a", 0.2), _chain_run("b", float("nan")), _chain_run("c", 0.3)]
    panel = allomt.assess_violin_consensus(cases)
    view = panel.map_for("chain")
    crossing = _pair(view, (1, 2))
    assert crossing.together == (False, None, False)
    assert crossing.fraction == 0 and crossing.bridge_fraction == 1
    assert crossing.supported == 2
    assert crossing.by_replicate == allomt.PairDisagreement(0, 1, 3)
    assert (
        crossing.by_tie_break == crossing.by_setting == allomt.PairDisagreement(0, 0, 0)
    )
    assert crossing.by_setting.fraction is None
    assert _pair(view, (0, 4)).fraction is None
    assert _pair(view, (0, 4)).by_replicate == allomt.PairDisagreement(0, 0, 3)
    assert _pair(panel.map_for("chain", contact_only=True), (1, 2)).supported == 3
    contrast = panel.against_contacts("chain")
    assert len(contrast.incomplete) == 8
    assert contrast.gained_bridges == contrast.lost_bridges == ()
    assert contrast.unchanged == ((0, 1), (2, 3))


def test_partial_unanimity_never_creates_a_core():
    full = _chain_run("a", 0.2, "full")
    strict = _chain_run("a", 0.2, "strict", threshold=0.9)
    panel = allomt.assess_violin_consensus([strict, full])
    view = panel.map_for("chain")
    assert view.cores == tuple((i,) for i in range(5))
    partial = _pair(view, (0, 1))
    assert partial.fraction == 1 and partial.together == (True, None)
    assert partial.by_setting == allomt.PairDisagreement(0, 0, 1)
    changes = panel.setting_changes("chain", "full", "strict")
    assert len(changes.incomplete) == 10
    assert not changes.joined + changes.separated + changes.opposed
    assert panel.map_for("chain", contact_only=True).cores == ((0, 1), (2, 3), (4,))


def test_axis_counts_against_direct_enumeration():
    runs = [
        _chain_run(rep, c, key, cutoff)
        for rep, c in (("a", 0.2), ("b", 0.9), ("c", float("nan")))
        for key, cutoff in (("all", 0), ("medium", 0.25), ("strong", 0.8))
    ]
    panel = allomt.assess_violin_consensus(reversed(runs))
    assert panel == allomt.assess_violin_consensus(runs)
    keys = [(r.replicate, r.setting, r.comparison.tie_break) for r in panel.runs]
    for view in panel.maps:
        for pair in view.pairs:
            for i, score in enumerate(
                (pair.by_replicate, pair.by_setting, pair.by_tie_break)
            ):
                comparisons = [
                    (pair.together[a], pair.together[b])
                    for a, b in combinations(range(len(keys)), 2)
                    if [k for k in range(3) if keys[a][k] != keys[b][k]] == [i]
                ]
                observed = [
                    (a, b) for a, b in comparisons if a is not None and b is not None
                ]
                assert score == allomt.PairDisagreement(
                    sum(a != b for a, b in observed), len(observed), len(comparisons)
                )


def test_disagreement_counts_pairs_of_runs_not_votes():
    a, b, c = _chain_run("A", 0.2), _chain_run("B", 0.9), _chain_run("C", 0.3)
    result = allomt.assess_violin_consensus([a, b, c])
    pair = _pair(result.map_for("chain"), (1, 2))
    assert pair.together == (False, True, False)
    assert pair.fraction == pytest.approx(1 / 3)
    assert pair.by_replicate == allomt.PairDisagreement(2, 3, 3)
    assert pair.by_replicate.fraction == pytest.approx(2 / 3)


def test_permuted_community_and_configuration_order(panel):
    start = panel.runs[0]
    case = start.comparison
    row, *others = case.configurations
    graph = row.weighted
    selected = replace(graph.selected, communities=graph.selected.communities[::-1])
    levels = tuple(
        selected if i == graph.selected_index else level
        for i, level in enumerate(graph.levels)
    )
    moved = replace(row, weighted=replace(graph, levels=levels))
    variant = replace(case, configurations=(*others, moved))
    result = allomt.assess_violin_consensus(
        [replace(start, comparison=variant), *panel.runs[1:]]
    )
    assert result.maps == panel.maps


def test_incompatible_design_and_unknown_labels(panel):
    first, second = panel.runs[:2]
    check = allomt.assess_violin_consensus
    with pytest.raises(ValueError, match="at least two"):
        check([first])
    with pytest.raises(ValueError, match="duplicate"):
        check([first, first])
    with pytest.raises(ValueError, match="same comparison"):
        check([first, replace(first, replicate="copy")])
    with pytest.raises(ValueError, match="complete"):
        check(panel.runs[:-1])
    with pytest.raises(TypeError, match="ViolinRun"):
        check([first, second.comparison])
    with pytest.raises(ValueError, match="replicate"):
        check([first, replace(second, replicate=" ")])
    changed = replace(
        second.comparison,
        configurations=tuple(
            replace(r, provenance="different") for r in second.comparison.configurations
        ),
    )
    with pytest.raises(ValueError, match="identical mapped inputs"):
        check([first, replace(second, comparison=changed)])
    with pytest.raises(ValueError, match="threshold"):
        check([_chain_run("a", 0.2), _chain_run("b", 0.2, threshold=0.3)])
    with pytest.raises(KeyError):
        panel.map_for("absent")
    with pytest.raises(KeyError):
        panel.setting_changes("before", "absent", "variant")
    with pytest.raises(TypeError, match="boolean"):
        panel.changes("before", "after", contact_only=1)


def test_mismatched_reference_roles_nodes_and_labels(panel):
    first, second = panel.runs[0], panel.runs[2]
    case = second.comparison
    row, *rest = case.configurations

    def invalid(message, **edits):
        other = replace(second, comparison=replace(case, **edits))
        with pytest.raises(ValueError, match=message):
            allomt.assess_violin_consensus([first, other])

    invalid("share a reference", reference=replace(case.reference, source_id="other"))
    invalid("roles", backbone_sidechains=((3, 2),))
    invalid("labels", configurations=tuple(rest))
    invalid(
        "reference atoms",
        configurations=(replace(row, atom_map=row.atom_map[1:]), *rest),
    )
    graph = row.weighted
    level = replace(graph.selected, communities=((0, 1), (3, 4, 5)))
    incomplete = replace(graph, levels=(graph.levels[0], level), selected_index=1)
    invalid("exactly once", configurations=(replace(row, weighted=incomplete), *rest))


def test_credits_are_local_and_reusable(panel):
    ackredit = pytest.importorskip("ackredit")
    assert panel.attribution["status"] == "offline"
    with (
        ackredit.session("communities"),
        allomt.attribution(),
        ackredit.capture("saved maps") as run,
    ):
        one = allomt.assess_violin_consensus(panel.runs)
        two = allomt.assess_violin_consensus(panel.runs)
    assert one == two == panel
    for result in (one, two):
        record = result.attribution
        assert record["status"] == "recorded"
        assert {i["id"] for i in record["ackredit"]["items"]} == CREDITS
        assert record["references"] == record["ackredit"]["items"]
        assert all(
            u["roles"] == ["scientific_criterion"]
            and u["used_by"] == "allomt.assess_violin_consensus"
            for u in record["ackredit"]["uses"]
        )
        assert all(
            not CREDITS.intersection(
                i["id"] for i in r.comparison.attribution["references"]
            )
            for r in result.runs
        )
    assert {i["id"] for i in run.attribution.to_dict()["items"]} == CREDITS
    one.attribution["ackredit"]["items"][0]["authors"].clear()
    assert two.attribution["ackredit"]["items"][0]["authors"]
    assert run.attribution.report("bibtex").count("@article") == 2


def test_single_node_has_no_pair_credit():
    nx = pytest.importorskip("networkx")
    ref = allomt.ReceptorContext("singleton", "A", (0,))
    model = allomt.CommunicationModel(ref, (0,), (), ((1,),), "one node")
    runs = [
        allomt.ViolinRun(
            "A",
            "fixed",
            allomt.compare_violin_communities(
                {"alone": model}, reference=ref, graph_backend=nx, tie_break=t
            ),
        )
        for t in ("first", "last")
    ]
    result = allomt.assess_violin_consensus(runs)
    assert result.map_for("alone").pairs == ()
    assert result.map_for("alone").cores == ((0,),)
    assert result.attribution["references"] == []


def test_villin_cutoff_versus_edge_order(example):
    path = os.getenv("ALLOMT_VILLIN_H5")
    if not path:
        pytest.skip("Set ALLOMT_VILLIN_H5 to the pinned MolSysMT villin trajectory")
    import ackredit
    import elastnetmt

    with (
        ackredit.session("villin"),
        allomt.attribution(),
        elastnetmt.attribution(),
        ackredit.capture("panel") as run,
    ):
        panel = example.villin(Path(path), recording=True)
    view = panel.map_for("villin")
    assert Counter(p.fraction for p in view.pairs) == {
        0: 446,
        0.25: 41,
        0.5: 29,
        0.75: 38,
        1: 76,
    }
    assert all(
        p.by_replicate.fraction is None and p.bridge_fraction is None
        for p in view.pairs
    )
    assert sorted(len(c) for c in view.cores) == [1] * 6 + [2, 3, 4, 6, 6, 9]
    tie = {p.atoms for p in view.pairs if p.by_tie_break.different}
    parameter = {p.atoms for p in view.pairs if p.by_setting.different}
    assert (len(tie), len(parameter), len(tie & parameter)) == (82, 107, 81)
    weighted = panel.setting_changes("villin", "7 angstrom", "8 angstrom")
    control = panel.setting_changes(
        "villin", "7 angstrom", "8 angstrom", contact_only=True
    )
    assert (len(weighted.joined), len(weighted.separated)) == (15, 11)
    assert len(weighted.unchanged) == 523 and len(weighted.intermittent) == 79
    assert weighted.opposed == ((55, 206), (55, 220))
    assert not weighted.incomplete
    assert (len(control.joined), len(control.separated), len(control.unchanged)) == (
        36,
        15,
        579,
    )
    assert len(set(weighted.joined) & set(control.joined)) == 9
    assert len(set(weighted.separated) & set(control.separated)) == 5
    assert len(set(weighted.joined + weighted.separated) & set(control.unchanged)) == 12
    local = {i["id"] for i in panel.attribution["ackredit"]["items"]}
    assert local == CREDITS
    combined = {i["id"].lower() for i in run.attribution.to_dict()["items"]}
    assert (
        CREDITS | {"doi:10.1063/5.0138175", "doi:10.1016/s1359-0278(97)00024-2"}
        <= combined
    )
    assert "doi:10.1073/pnas.1418402111" not in combined
