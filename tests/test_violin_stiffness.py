"""Check intervention scope, mechanical controls and paired community changes."""

import os
from dataclasses import replace
from math import sqrt
from pathlib import Path

import pytest

import allomt

nx = pytest.importorskip("networkx")
RODGERS = "doi:10.1371/journal.pbio.1001651"
REFERENCE = allomt.ReceptorContext("chain", "A", (0, 12, 2, 3, 11, 5, 13))


class Chain:
    """Three-node reference and exact x4 endpoint response, in nonlocal numbering."""

    atom_indices = (4, 1, 6)
    contacts = ((False, True, False), (True, False, True), (False, True, False))

    def __init__(self, *, spring):
        self.last_attribution = {"test": ["chain"]}
        if callable(spring):
            self.left, self.right = spring(None, [(1, 4), (6, 1)])
        else:
            self.left = self.right = spring

    def node_map(self):
        return {"atom_index": self.atom_indices, "group_index": (11, 12, 13)}

    def get_force_constant_matrix(self):
        a, b = self.left, self.right
        return ((a, -a, 0), (-a, a + b, -b), (0, -b, b))

    def get_cross_correlations(self, *, n_modes):
        assert n_modes == "all"
        if self.left == self.right:
            a, b, c = -1 / sqrt(10), -1 / sqrt(10), -4 / 5
        else:
            assert (self.left, self.right) == (4, 1)
            a, b, c = 1 / sqrt(10), -7 / sqrt(85), -5 / sqrt(34)
        return ((1, a, c), (a, 1, b), (c, b, 1))


CHAIN = allomt.ViolinNetwork("one", "chain", Chain, "analytical three-node path")


def _scan(*networks, groups=(11, 12), factors=(4,)):
    return allomt.scan_violin_stiffness(
        networks or [CHAIN],
        reference=REFERENCE,
        groups=groups,
        factors=factors,
        graph_backend=nx,
    )


def test_control_and_endpoint_sign_flip():
    scan = _scan()
    assert len(scan.consensus.runs) == 2
    assert [r.comparison.tie_break for r in scan.consensus.runs] == ["first", "last"]
    baseline, doubled, left, center = scan.evaluations
    assert not baseline.modified_contacts
    assert doubled.modified_contacts == center.modified_contacts == ((1, 4), (1, 6))
    assert left.modified_contacts == ((1, 4),)
    assert left.max_abs_correlation_change == pytest.approx(2 / sqrt(10))
    assert center.max_abs_correlation_change == doubled.max_abs_correlation_change == 0
    endpoint, middle = scan.effects
    assert (endpoint.group, endpoint.atom, endpoint.factor) == (11, 4, 4)
    assert endpoint.outside_atoms == (6,) and middle.outside_atoms == ()
    assert endpoint.changes == middle.changes == scan.uniform_control
    assert len(endpoint.changes.unchanged) == 3
    assert endpoint.correlations == ()
    assert not endpoint.outside.unchanged
    for run in scan.consensus.runs:
        unit, global_scale, end, all_edges = run.comparison.configurations
        assert unit.contacts[0].correlation == -end.contacts[0].correlation
        assert unit.contacts == global_scale.contacts == all_edges.contacts
        assert unit.contact_only == end.contact_only
        assert end.contacts[1].correlation == pytest.approx(-7 / sqrt(85))


def test_paired_replicates_and_settings_do_not_repeat_mechanics():
    calls = []

    def build(*, spring):
        model = Chain(spring=spring)
        calls.append(model)
        return model

    networks = [
        replace(CHAIN, build=build, setting=s, replicate=r)
        for r in ("one", "two")
        for s in ("a", "b")
    ]
    scan = _scan(*networks)
    assert len(calls) == len(scan.evaluations) == 16
    assert len(scan.consensus.runs) == 8
    calls[0].last_attribution["test"].clear()
    assert scan.evaluations[0].provider_attribution["test"] == ["chain"]
    assert {e.setting for e in scan.evaluations} == {"a", "b"}


@pytest.mark.parametrize(
    "factors", [(), (1,), (0,), (-1,), (2, 2), (float("inf"),), (True,)]
)
def test_bad_factors(factors):
    with pytest.raises(ValueError, match="factor"):
        _scan(factors=factors)


def test_invalid_design_and_targets():
    with pytest.raises(ValueError, match="target"):
        _scan(groups=(11, 11))
    with pytest.raises(ValueError, match="representative"):
        _scan(groups=(0,))
    with pytest.raises(TypeError, match="ordered"):
        _scan(groups={11})
    with pytest.raises(ValueError, match="provenance"):
        _scan(replace(CHAIN, provenance=" "))
    with pytest.raises(ValueError, match="duplicate"):
        _scan(CHAIN, CHAIN)
    with pytest.raises(ValueError, match="complete"):
        _scan(CHAIN, replace(CHAIN, replicate="two", setting="other"))
    with pytest.raises(TypeError, match="callable"):
        _scan(replace(CHAIN, build=None))


@pytest.mark.parametrize(
    "fault,message",
    [
        ("ignored", "force constants"),
        ("other endpoint", "force constants"),
        ("bad diagonal", "zero row sums"),
        ("new edge", "physical contacts"),
        ("node", "correspondence"),
        ("scale", "uniform rescaling"),
        ("asymmetric", "symmetric GNM"),
        ("nonfinite", "finite"),
        ("anisotropic", "square"),
    ],
)
def test_reject_invalid_mechanical_experiments(fault, message):
    def build(*, spring):
        model = Chain(spring=spring)
        if callable(spring):
            if fault == "ignored":
                model.left = 1.0
            elif fault == "other endpoint":
                model.right = 4.0
            elif fault == "bad diagonal":
                model.get_force_constant_matrix = lambda: (
                    (1, -4, 0),
                    (-4, 5, -1),
                    (0, -1, 1),
                )
            elif fault == "new edge":
                model.contacts = ((0, 1, 1), (1, 0, 1), (1, 1, 0))
                model.get_force_constant_matrix = lambda: (
                    (8, -4, -4),
                    (-4, 5, -1),
                    (-4, -1, 5),
                )
            elif fault == "node":
                model.atom_indices = (4, 1, 5)
            elif fault == "asymmetric":
                model.get_cross_correlations = lambda **kw: (
                    (1, 0, 0),
                    (0.2, 1, 0),
                    (0, 0, 1),
                )
            elif fault == "nonfinite":
                model.get_cross_correlations = lambda **kw: (
                    (1, 0, float("nan")),
                    (0, 1, 0),
                    (0, 0, 1),
                )
            elif fault == "anisotropic":
                model.get_force_constant_matrix = lambda: ((1,) * 9,) * 9
        elif spring == 2 and fault == "scale":
            model.get_cross_correlations = lambda **kw: (
                (1, 0, 0),
                (0, 1, 0),
                (0, 0, 1),
            )
        return model

    with pytest.raises(ValueError, match=message):
        _scan(replace(CHAIN, build=build), groups=(11,))


def _ids(record):
    return {item["id"] for item in record["ackredit"]["items"]}


def test_credit_scope_for_analytical_inputs_and_failures():
    ackredit = pytest.importorskip("ackredit")
    offline = _scan()
    assert offline.attribution["status"] == "offline"
    assert [i["id"] for i in offline.attribution["references"]] == [RODGERS]
    with ackredit.session("local springs"), allomt.attribution():
        with pytest.raises(ValueError):
            _scan(groups=(0,))
        assert not ackredit.get_attribution().to_dict()["items"]
        with ackredit.capture("analysis") as captured:
            scan = _scan()
            again = _scan()
    assert scan == again == offline
    assert _ids(scan.attribution) == _ids(again.attribution) == {RODGERS}
    assert scan.attribution["ackredit"]["uses"][0]["roles"] == ["scientific_criterion"]
    assert RODGERS not in _ids(scan.consensus.attribution)
    assert all(
        RODGERS not in _ids(run.comparison.attribution) for run in scan.consensus.runs
    )
    combined = {i["id"] for i in captured.attribution.to_dict()["items"]}
    assert {
        RODGERS,
        "doi:10.1063/5.0138175",
        "doi:10.1038/srep00336",
        f"software:networkx:{nx.__version__}",
    } <= combined
    assert not any("elastnetmt" in i.lower() for i in combined)
    assert (
        captured.attribution.report("bibtex").count(
            "doi = {10.1371/journal.pbio.1001651}"
        )
        == 1
    )


def test_saved_villin_stiffness_and_provider_attribution(monkeypatch):
    path = os.getenv("ALLOMT_VILLIN_H5")
    if not path:
        pytest.skip("Set ALLOMT_VILLIN_H5 to the pinned MolSysMT villin trajectory")
    import ackredit
    import elastnetmt

    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import scan_violin_stiffness as example

    # First three C-alpha nodes form a path at this cutoff. The GNM can
    # be checked directly using two independent spring extensions.
    system, reference = example.villin_system(Path(path))
    path_network = example.network(system, (8, 25, 44), "4.5 angstrom")
    chain = allomt.scan_violin_stiffness(
        [path_network],
        reference=reference,
        groups=(1, 2),
        factors=(4,),
        graph_backend=nx,
    )
    assert [e.max_abs_correlation_change for e in chain.evaluations] == pytest.approx(
        [0, 0, 2 / sqrt(10), 0], abs=1e-12
    )
    for run in chain.consensus.runs:
        unit, _, endpoint, center = run.comparison.configurations
        assert [s.correlation for s in unit.contacts] == pytest.approx(
            [-1 / sqrt(10)] * 2
        )
        assert [s.correlation for s in endpoint.contacts] == pytest.approx(
            [1 / sqrt(10), -7 / sqrt(85)]
        )
        assert (
            endpoint.weighted.selected.communities
            == center.weighted.selected.communities
            == ((8, 25, 44),)
        )

    with (
        ackredit.session("villin"),
        allomt.attribution(),
        elastnetmt.attribution(),
        ackredit.capture("scan") as workflow,
    ):
        scan, names = example.villin(Path(path))
    assert len(scan.consensus.runs) == 4
    assert len(scan.evaluations) == 16
    assert len(scan.uniform_control.unchanged) == 630
    assert [len(e.modified_contacts) for e in scan.evaluations] == [
        0,
        122,
        8,
        8,
        8,
        8,
        9,
        9,
        0,
        143,
        9,
        9,
        10,
        10,
        10,
        10,
    ]
    for evaluation in (scan.evaluations[1], scan.evaluations[9]):
        assert evaluation.max_abs_correlation_change < 1e-12
    for run in scan.consensus.runs:
        baseline = run.comparison.configurations[0]
        assert all(
            c.contact_only == baseline.contact_only
            for c in run.comparison.configurations
        )
    assert [(names[e.atom], e.factor) for e in scan.effects] == [
        (name, scale) for name in ("ASP46", "PHE58", "LYS70") for scale in (0.5, 2.0)
    ]
    assert [
        (len(e.changes.joined), len(e.changes.separated)) for e in scan.effects
    ] == [(0, 0), (0, 0), (0, 0), (2, 3), (9, 0), (0, 0)]
    for e in scan.effects:
        affected = {
            a
            for run in scan.evaluations
            if run.label == e.label
            for pair in run.modified_contacts
            for a in pair
        }
        assert set(e.outside_atoms) == set(names) - affected
        assert all(a not in affected and b not in affected for a, b in e.outside.joined)
        assert not e.outside.separated
        assert len(e.correlations) == 2 * len(e.changes.joined + e.changes.separated)
    phenyl, lysine = scan.effects[3:5]
    assert phenyl.outside.joined == ((25, 44),)
    assert len(lysine.outside.joined) == 9
    assert all(a == 25 for a, b in lysine.outside.joined)
    assert (names[25], names[44]) == ("LEU42", "SER43")
    for e, expected in (
        (phenyl, [-0.0108048, -0.0151926]),
        (lysine, [0.0061506, 0.0084497]),
    ):
        evidence = [p for p in e.correlations if p.atoms == (25, 44)]
        assert all(p.contact for p in evidence)
        assert [p.difference for p in evidence] == pytest.approx(expected, abs=1e-7)
    assert any(not p.contact for p in lysine.correlations)
    software = f"software:elastnetmt:{elastnetmt.__version__}"
    assert _ids(scan.attribution) == {RODGERS, software}
    assert {
        use["item_id"]: use["roles"] for use in scan.attribution["ackredit"]["uses"]
    } == {RODGERS: ["scientific_criterion"], software: ["executed_software"]}
    gnm = "doi:10.1016/s1359-0278(97)00024-2"
    assert all(
        gnm in {i.lower() for i in _ids(e.provider_attribution)}
        for e in scan.evaluations
    )
    combined = {i["id"].lower() for i in workflow.attribution.to_dict()["items"]}
    assert {
        RODGERS,
        software,
        gnm,
        "doi:10.1063/5.0138175",
        "doi:10.1038/srep00336",
        f"software:networkx:{nx.__version__}",
    } <= combined
    assert "doi:10.1073/pnas.1418402111" not in combined


def _report(*networks, pairs=((4, 1), (6, 4)), groups=(11, 12)):
    return allomt.scan_stiffness_reporters(
        networks or (CHAIN,),
        reference=REFERENCE,
        groups=groups,
        factors=(4,),
        pairs=pairs,
    )


def test_reporters_keep_changed_and_unchanged_pairs_without_partition_selection(
    monkeypatch,
):
    def forbidden(*args, **kwargs):
        pytest.fail("a fixed reporter must not invoke a community search")

    monkeypatch.setattr(nx.community, "girvan_newman", forbidden)
    scan = _report()
    assert scan.reference == REFERENCE
    assert len(scan.evaluations) == 4
    assert {v.provenance for v in scan.evaluations} == {CHAIN.provenance}
    assert scan.evaluations[1].max_abs_correlation_change == 0
    end, center = scan.effects
    assert (end.group, end.atom, end.factor, end.outside_atoms) == (11, 4, 4, (6,))
    left, far = end.correlations
    assert left.atoms == (1, 4) and left.contact
    assert left.before == pytest.approx(-1 / sqrt(10))
    assert left.difference == pytest.approx(2 / sqrt(10))
    assert not far.contact and far.atoms == (4, 6)
    assert far.before == pytest.approx(-0.8)
    assert far.after == pytest.approx(-5 / sqrt(34))
    assert len(center.correlations) == 2 and all(
        x.difference == 0 for x in center.correlations
    )


@pytest.mark.parametrize(
    "pairs",
    [
        (),
        ((1, 4), (4, 1)),
        ((4, 4),),
        ((1,),),
        ((4, 1, 6),),
        ((1, 7),),
        ((1, 5),),
        ((True, 4),),
    ],
)
def test_reporter_atoms_must_be_distinct_modeled_pairs(pairs):
    with pytest.raises(ValueError, match="reporter"):
        _report(pairs=pairs)


def test_reporter_panel_aligns_reordered_atom_indices_and_keeps_samples_distinct():
    class Reordered(Chain):
        def __init__(self, *, reverse=False, spring):
            super().__init__(spring=spring)
            self.order = (2, 0, 1) if reverse else (0, 1, 2)
            self.atom_indices = tuple(Chain.atom_indices[i] for i in self.order)
            self.contacts = self.reorder(Chain.contacts)

        def node_map(self):
            return {
                "atom_index": self.atom_indices,
                "group_index": tuple(
                    REFERENCE.atom_groups[a] for a in self.atom_indices
                ),
            }

        def reorder(self, matrix):
            return tuple(tuple(matrix[i][j] for j in self.order) for i in self.order)

        def get_force_constant_matrix(self):
            return self.reorder(super().get_force_constant_matrix())

        def get_cross_correlations(self, *, n_modes):
            return self.reorder(super().get_cross_correlations(n_modes=n_modes))

    panel = (
        replace(CHAIN, build=Reordered),
        replace(
            CHAIN, replicate="two", build=lambda **kw: Reordered(reverse=True, **kw)
        ),
    )
    scan = _report(*panel)
    for e in scan.effects:
        a, b, c, d = e.correlations
        assert (a.replicate, c.replicate) == ("one", "two")
        assert (replace(a, replicate="two"), replace(b, replicate="two")) == (c, d)
    with pytest.raises(TypeError, match="same GNM provider"):
        _report(CHAIN, panel[1])


def test_reporter_rejects_disconnected_network_without_isolated_nodes():
    class Dimers:
        atom_indices = (4, 1, 6, 0)
        contacts = ((0, 1, 0, 0), (1, 0, 0, 0), (0, 0, 0, 1), (0, 0, 1, 0))
        last_attribution = {}

        def __init__(self, *, spring):
            self.weights = (
                spring(None, [(4, 1), (6, 0)]) if callable(spring) else (spring, spring)
            )

        def node_map(self):
            return {"atom_index": self.atom_indices, "group_index": (11, 12, 13, 0)}

        def get_force_constant_matrix(self):
            a, b = self.weights
            return ((a, -a, 0, 0), (-a, a, 0, 0), (0, 0, b, -b), (0, 0, -b, b))

        def get_cross_correlations(self, *, n_modes):
            return ((1, -1, 0, 0), (-1, 1, 0, 0), (0, 0, 1, -1), (0, 0, -1, 1))

    with pytest.raises(ValueError, match="connected"):
        _report(replace(CHAIN, build=Dimers))


def test_reporter_method_credit_excludes_graph_and_unexecuted_provider():
    ackredit = pytest.importorskip("ackredit")
    offline = _report()
    assert offline.attribution["status"] == "offline"
    with ackredit.session("fixed pairs"), allomt.attribution():
        with pytest.raises(ValueError):
            _report(pairs=((0, 1),))
        assert not ackredit.get_attribution().to_dict()["items"]
        with ackredit.capture("repeated observations") as run:
            a, b = _report(), _report()
    assert a == b == offline
    for attribution in (a.attribution, b.attribution):
        assert _ids(attribution) == {RODGERS}
    assert {i["id"] for i in run.attribution.to_dict()["items"]} == {RODGERS}
    assert (
        run.attribution.report("bibtex").count("doi = {10.1371/journal.pbio.1001651}")
        == 1
    )
