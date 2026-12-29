"""Controls and numerical replays for devguide/pdz2_holdout.md."""

import csv
import hashlib
import os
from collections import Counter
from contextlib import closing
from itertools import combinations, product
from pathlib import Path
from statistics import fmean

import pytest

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "devguide/validation/pdz2_holdout"
PRIOR = TABLES.parent / "pdz2_motion"


@pytest.fixture
def case(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "examples"))
    import compare_pdz2_holdout as app

    return app


def read(name, root=TABLES):
    with (root / f"{name}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_matching_uses_both_reporters_and_both_degrees(case):
    from _pdz2_holdout import match_controls

    features = {
        8: (12, 17, 6, 9),
        6: (12, 17, 6, 9),  # too close in sequence
        11: (11, 17, 6, 9),
        4: (13, 17, 6, 9),  # tied with 11
        17: (9, 20, 4, 11),  # all inclusive limits
        18: (12, 20.01, 6, 9),
        19: (12, 17, 3, 9),
        20: (12, 17, 6, 12),
    }
    assert match_controls(features) == [4, 11, 17]
    assert match_controls({8: (11, 17, 6, 9), 3: (8, 17, 6, 9)}) == []
    with pytest.raises(ValueError, match="remote"):
        match_controls({8: (8, 17, 6, 9)})


def test_frozen_contacts_ignore_evaluation_occupancies(case):
    import allomt

    ref = allomt.ReceptorContext("fixture", "CA", case.NODES)
    keys = tuple(product(case.SUBSETS, case.SYSTEM_LABELS))

    def setup(even):
        values = {
            (part, s): (0.75 if part == "odd" else even, 0.2 if part == "odd" else -0.7)
            for part, s in keys
        }
        held_only = {
            (part, s): (0.74 if part == "odd" else even, 0.5) for part, s in keys
        }
        return {(0, 1): values, (1, 2): held_only}

    def model(even, rule, part):
        return case.models(setup(even), ref, rule, "7 angstrom", part)["pdz2-apo"]

    for occ in (0.0, 1.0):
        discovery = model(occ, "frozen", "odd")
        evaluation = model(occ, "frozen", "even")
        assert discovery.contacts == evaluation.contacts == ((0, 1),)
        assert discovery.correlations[0][1] == 0.2
        assert evaluation.correlations[0][1] == -0.7
    assert model(0.0, "local", "even").contacts == ()
    assert model(1.0, "local", "even").contacts == ((0, 1), (1, 2))


def test_half_sample_edges_recover_previous_measurement(case):
    data = case.read_edges(read("edges"))
    full = {
        (r["cutoff"], int(r["i"]) - 1, int(r["j"]) - 1): r for r in read("edges", PRIOR)
    }
    recovered = set()
    for cutoff, edges in data.items():
        for (i, j), values in edges.items():
            averaged = {}
            for label in case.SYSTEM_LABELS:
                a, b = (values[part, label] for part in case.SUBSETS)
                averaged[label] = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
            minimum = min(o for o, _ in averaged.values())
            if minimum >= 0.75:
                key = (cutoff, i, j)
                recovered.add(key)
                row = full[key]
                assert minimum == pytest.approx(
                    float(row["min_occupancy"]), abs=1e-14, rel=0
                )
                for label, (_, correlation) in averaged.items():
                    assert correlation == pytest.approx(
                        float(row[label]), abs=1e-14, rel=0
                    )
    assert recovered == full.keys()


def test_frozen_graph_keeps_contacts_below_evaluation_threshold(case):
    import allomt

    ref = allomt.ReceptorContext("verified runs", "CA", case.NODES)
    data = case.read_edges(read("edges"))
    for cutoff, size, missing in (("7 angstrom", 287, 23), ("8 angstrom", 366, 22)):
        edges = data[cutoff]
        shared = {}
        for part in case.SUBSETS:
            local = case.models(edges, ref, "local", cutoff, part)
            shared[part] = set.intersection(*(set(m.contacts) for m in local.values()))
            frozen = case.models(edges, ref, "frozen", cutoff, part)
            for model in frozen.values():
                assert set(model.contacts) == shared["odd"]
        assert len(shared["odd"]) == size
        assert len(shared["odd"] - shared["even"]) == missing


def test_invalid_edge_panels(case):
    rows = read("edges")
    for field, value in (
        ("cutoff", "7 nm"),
        ("i", 0),
        ("weight_odd_pdz2-apo", "nan"),
        ("occupancy_even_pdz2-pep", "1.1"),
        ("weight_even_pdz2-apo", "0.1"),
    ):
        with pytest.raises(ValueError):
            case.read_edges([{**rows[0], field: value}, *rows[1:]])
    for bad in (rows[1:], [*rows, rows[0]]):
        with pytest.raises(ValueError):
            case.read_edges(bad)


def test_community_replay_credits_only_executed_graph_work(case, monkeypatch, tmp_path):
    import compare_pdz2_motion as prior

    import allomt

    ackredit = pytest.importorskip("ackredit")
    from _pdz2_holdout import write_tables

    for mod in (case, prior):
        monkeypatch.setattr(mod, "NODES", tuple(range(3)))
        monkeypatch.setattr(mod, "REPORTER", (0, 2))
    monkeypatch.setattr(case, "TRACKED", {(0, 2)})
    selected = [row for row in read("edges") if int(row["j"]) <= 3]
    write_tables(tmp_path, {"edges": selected})
    path = tmp_path / "edges.csv"
    with ackredit.session("holdout fixture"), allomt.attribution():
        tables = case.replay(path, True)
        bib = ackredit.get_attribution().report("bibtex")
    assert len(tables["partitions"]) == 128
    assert sum(r["total"] for r in tables["transfer"]) == 3 * 8
    assert bib.count("@") == 10
    assert hashlib.sha256(path.read_bytes()).hexdigest() in bib
    assert (
        "NetworkX" in bib and "10.1063/5.0138175" in bib and "10.1038/srep00336" in bib
    )
    assert all(
        x not in bib
        for x in (
            "10.1002/prot.340110305",
            "MolSysMT",
            "ElastNetMT",
            "10.5061/dryad.3r2280gf2",
        )
    )


def test_matched_snapshot_coverage_and_unchanged_val9(case):
    import summarize_pdz2_holdout as app

    assignments = app.read_matches(TABLES)
    observations = app.observations(TABLES)
    assert len(assignments) == 80 and len(observations) == 320
    assert (
        None not in assignments.values() and list(assignments.values()).count(6) == 37
    )
    for cutoff, expected, without_six in (
        ("7 angstrom", 37, 13),
        ("8 angstrom", 71, 34),
    ):
        wins = [
            key
            for (key, c, f), (x, y) in observations.items()
            if c == cutoff and f == 2 and abs(x) > abs(y)
        ]
        assert len(wins) == expected
        assert sum(assignments[k] != 6 for k in wins) == without_six
    for row in read("stiffness", PRIOR):
        key = row["system"], int(row["run"]), int(row["offset"])
        x, y = observations[key, row["cutoff"], float(row["factor"])]
        assert x == float(row["difference"])
        assert (y is None) == (assignments[key] is None)
    generated = list(app.summarize(TABLES))
    assert [{k: str(v) for k, v in r.items()} for r in generated] == read("matched")
    for row in generated:
        arms = case.SYSTEM_LABELS if row["system"] == "all" else [row["system"]]
        values = {
            k: v
            for (k, c, f), v in observations.items()
            if c == row["cutoff"]
            and f == row["factor"]
            and k[0] in arms
            and v[1] is not None
        }
        runs = {k[:2] for k in values}
        assert len(values) == row["snapshots"] and len(runs) == row["runs"]
        assert sum(abs(a) > abs(b) for a, b in values.values()) == row["larger"]
        if runs:
            for index, name in enumerate(("abs_val9", "abs_control")):
                means = [
                    fmean(abs(v[index]) for k, v in values.items() if k[:2] == r)
                    for r in runs
                ]
                assert float(row[name]) == pytest.approx(fmean(means), abs=1e-9, rel=0)


def test_missing_matches_are_excluded_without_imputing_zero(case, tmp_path):
    import summarize_pdz2_holdout as app
    from _pdz2_holdout import write_tables

    targets = [r for r in read("controls") if r["residue"] == "9"]
    rows = [dict(r, control="", response="") for r in read("responses")]
    write_tables(tmp_path, dict(controls=targets, responses=rows))
    results = list(app.summarize(tmp_path))
    assert len(results) == 20
    assert all(
        r["runs"] == r["snapshots"] == 0 and r["val9"] == r["control"] == ""
        for r in results
    )


@pytest.mark.parametrize(
    "table,field,value",
    [
        ("controls", "unit", "nm"),
        ("controls", "d72", "nan"),
        ("controls", "degree8", 0),
        ("responses", "control", "9"),
        ("responses", "response", "nan"),
        ("responses", "offset", "0"),
    ],
)
def test_bad_snapshot_tables(case, table, field, value, tmp_path):
    import summarize_pdz2_holdout as app
    from _pdz2_holdout import write_tables

    inputs = {name: read(name) for name in ("controls", "responses")}
    inputs[table][0][field] = value
    write_tables(tmp_path, inputs)
    with pytest.raises(ValueError):
        app.observations(tmp_path)


def test_transfer_from_local_partition_labels(case):
    import summarize_pdz2_holdout as app

    rows = read("partitions")
    maps = {}
    for row in rows:
        key = tuple(
            row[k] for k in ("rule", "graph", "subset", "system", "cutoff", "tie")
        )
        values = tuple(map(int, row["membership"].split()))
        assert len(values) == 96 and len(set(values)) == int(row["communities"])
        assert int(row["lysines_together"]) == (values[37] == values[71])
        maps[key] = values
    assert len(maps) == len(rows) == 128
    matrices = read("transfer")
    assert len(matrices) == 48
    summary = {(r["rule"], r["graph"], r["start"]): r for r in app.communities(TABLES)}
    stored_pairs = read("pairs")
    expected_pairs = {}

    def classify(rule, graph, part, arms, i, j):
        signs = set()
        for c, t in product(case.CUTOFFS, case.TIES):
            before, after = (maps[rule, graph, part, s, c, t] for s in arms)
            signs.add((after[i] == after[j]) - (before[i] == before[j]))
        if signs == {0}:
            return "unchanged"
        if signs == {1}:
            return "joined"
        if signs == {-1}:
            return "separated"
        return "opposed" if {-1, 1} <= signs else "intermittent"

    for rule, graph, start in product(
        case.RULES, ("weighted", "contacts"), case.SYSTEMS
    ):
        counts = Counter()
        for i, j in combinations(case.NODES, 2):
            a, b = (
                classify(rule, graph, p, case.SYSTEMS[start], i, j)
                for p in case.SUBSETS
            )
            counts[a, b] += 1
            if {a, b} & {"joined", "separated"} or (i, j) in case.TRACKED:
                expected_pairs[rule, start, graph, i + 1, j + 1] = (a, b)
        if (rule, graph) == ("frozen", "contacts"):
            assert counts == {("unchanged", "unchanged"): 4560}
        row = summary[rule, graph, start]
        direct = {"joined", "separated"}
        assert row["candidates"] == sum(
            n for (a, b), n in counts.items() if a in direct
        )
        assert row["repeated"] == sum(
            n for (a, b), n in counts.items() if a == b and a in direct
        )
        assert row["reversed"] == sum(
            n for (a, b), n in counts.items() if {a, b} == direct
        )
        assert row["validation_only"] == sum(
            n for (a, b), n in counts.items() if a not in direct and b in direct
        )
        panel = {
            r["discovery"]: r
            for r in matrices
            if (r["rule"], r["graph"], r["start"]) == (rule, graph, start)
        }
        assert set(panel) == set(case.CLASSES)
        for a, r in panel.items():
            assert int(r["total"]) == sum(counts[a, b] for b in case.CLASSES)
            assert all(int(r[b]) == counts[a, b] for b in case.CLASSES)
    assert len(expected_pairs) == len(stored_pairs)
    assert expected_pairs == {
        (r["rule"], r["start"], r["graph"], int(r["i"]), int(r["j"])): (
            r["discovery"],
            r["validation"],
        )
        for r in stored_pairs
    }


def test_repetition_depends_on_contact_rule_and_start(case):
    import summarize_pdz2_holdout as app

    totals = {
        (r["rule"], r["graph"], r["start"]): (
            r["candidates"],
            r["repeated"],
            r["reversed"],
        )
        for r in app.communities(TABLES)
    }
    assert totals["frozen", "weighted", "crystal"] == (16, 0, 0)
    assert totals["frozen", "weighted", "NMR"] == (0, 0, 0)
    assert totals["local", "weighted", "crystal"] == (18, 0, 0)
    assert totals["local", "weighted", "NMR"] == (134, 1, 5)
    assert totals["local", "contacts", "crystal"] == (39, 23, 0)
    assert totals["local", "contacts", "NMR"] == (80, 37, 0)
    assert all(r["lysines_together"] == "0" for r in read("partitions"))
    repeat = [
        r
        for r in read("pairs")
        if r["graph"] == "weighted"
        and r["discovery"] == r["validation"]
        and r["discovery"] in ("joined", "separated")
    ]
    assert [(r["i"], r["j"], r["discovery"]) for r in repeat] == [
        ("19", "51", "joined")
    ]


def test_first_snapshot_with_nondefault_units(case):
    root, refdir = os.getenv("ALLOMT_PDZ2_MD"), os.getenv("ALLOMT_PDZ2_STRUCTURES")
    if not root or not refdir:
        pytest.skip(
            "Set ALLOMT_PDZ2_MD and ALLOMT_PDZ2_STRUCTURES for the molecular replay"
        )
    import ackredit
    import elastnetmt as enm
    import measure_pdz2_holdout as live
    import molsysmt as msm
    import pyunitwizard as puw

    import allomt

    with closing(live.verified_runs(Path(root), Path(refdir))) as it:
        system, run, xyz, _ = next(it)
    src = msm.convert(str(Path(refdir) / "7QCX.pdb"), to_form="molsysmt.MolSys")
    template = msm.extract(src, selection='atom_name=="CA"', structure_indices=[0])
    key = system, run, 449
    with (
        puw.context(standard_units=["angstrom", "fs"]),
        ackredit.session("one matched comparison"),
        allomt.attribution(),
        enm.attribution(),
    ):
        template.structures = live.structures(xyz[[449]])
        distances = msm.structure.get_distances(template, pbc=False, **live.CPU)
        features = live.descriptors(puw.get_value(distances, to_unit="angstrom")[0])
        sites, results = live.matched_response(template, 0, key, features, True)
        bib = ackredit.get_attribution().report("bibtex")
    assert "10.1371/journal.pbio.1001651" in bib and "ElastNetMT" in bib
    assert "NetworkX" not in bib and "10.1002/prot.340110305" not in bib
    for name, generated in (("controls", sites), ("responses", results)):
        expected = [
            r
            for r in read(name)
            if (r["system"], int(r["run"]), int(r["offset"])) == key
        ]
        for row, saved in zip(generated, expected, strict=True):
            for k, v in row.items():
                if k in {"d38", "d72", "val9", "response"} and v != "":
                    assert float(v) == pytest.approx(float(saved[k]), abs=2e-9, rel=0)
                else:
                    assert str(v) == saved[k]
