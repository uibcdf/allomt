"""Reconstruct the PDZ2 contrasts and controls in devguide/pdz2_contrast.md."""

import csv
import gzip
import hashlib
from itertools import product
from pathlib import Path
from statistics import fmean

import pytest

import allomt

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "devguide/validation"
HERE = DATA / "pdz2_contrast"
MOTION = HERE / "motion.csv.gz"
PRIOR = DATA / "pdz2_holdout/partitions.csv"
REPORTER = DATA / "pdz2_motion/motion.csv"


@pytest.fixture
def case(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "examples"))
    import compare_pdz2_contrast as app

    return app


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_frozen_edges_match_the_earlier_weights_and_masks(case):
    from compare_pdz2_holdout import read_edges

    motion = case.read_motion(MOTION)
    old = read_edges(read(DATA / "pdz2_holdout/edges.csv"))
    assert len(case.PAIRS) == 4560
    for c, counts in zip(case.CUTOFFS, [(287, 285, 287), (366, 375, 378)], strict=True):
        assert tuple(len(case.contacts(p, c)) for p in motion.values()) == counts
        assert set(case.contacts(motion["odd"], c)) == {
            pair
            for pair, d in old[c].items()
            if min(d["odd", s][0] for s in case.SYSTEM_LABELS) >= 0.75
        }
        for pair, d in old[c].items():
            for half, system in case.KEYS:
                key = ("odd" if half == "A" else "even", system)
                assert d[key][1] == motion["odd"][pair][1][half, system]
    runs = {(r["system"], int(r["run"])): float(r["full"]) for r in read(REPORTER)}
    for split, panel in motion.items():
        for h, s in case.KEYS:
            ids = case.selected(split, h)
            assert len(ids) == 5
            assert panel[case.REPORTER][1][h, s] == pytest.approx(
                fmean(runs[s, i] for i in ids), rel=0, abs=5e-10
            )


def test_reconstruct_scores_from_correlations_and_membership(case):
    motion = case.read_motion(MOTION)
    groups = case.read_partitions(motion, PRIOR, HERE / "partitions.csv")
    assert len(groups) == 96
    assert all(g[37] != g[71] for g in groups.values())
    rows = read(HERE / "variation.csv")
    assert len(rows) == 84
    positive = {}
    for row in rows:
        split, scope, start = (row[k] for k in ("split", "scope", "start"))
        c, t, kind = (row[k] for k in ("cutoff", "tie", "observable"))
        panel = motion[split]
        pairs = case.PAIRS if scope == "all" else case.contacts(panel, c)
        assert len(pairs) == int(row["pairs"])
        maps = []
        for system, half in product(case.SYSTEMS[start], ("A", "B")):
            if kind == "coassignment":
                g = groups[split, c, t, half, system]
                maps.append({(i, j) for i, j in pairs if g[i] == g[j]})
            else:
                values = [panel[p][1][half, system] for p in pairs]
                maps.append(list(map(abs, values)) if kind == "magnitude" else values)

        def distance(x, y):
            if isinstance(x, set):
                return len(x ^ y) / len(pairs)
            return fmean((i - j) ** 2 for i, j in zip(x, y, strict=True))

        a, b, x, y = maps
        w1, w2 = distance(a, b), distance(x, y)
        between = fmean(distance(u, v) for u, v in product((a, b), (x, y)))
        within = (w1 + w2) / 2
        expected = dict(
            within_before=w1,
            within_after=w2,
            within=within,
            between=between,
            excess=between - within,
            direct=(distance(a, y) + distance(b, x)) / 2 - within,
            swapped=(distance(a, x) + distance(b, y)) / 2 - within,
        )
        for k, v in expected.items():
            assert float(row[k]) == pytest.approx(v, abs=5.1e-13, rel=0)
        if kind == "coassignment":
            positive.setdefault((scope, start), []).append(between > within)
            if (scope, start, split, c) == ("all", "crystal", "first", "8 angstrom"):
                assert (between > within) == (t == "last")
        else:
            assert min(expected["direct"], expected["swapped"]) > 0
    assert {k: sum(v) for k, v in positive.items()} == {
        ("all", "crystal"): 3,
        ("all", "NMR"): 7,
        ("edges", "crystal"): 2,
        ("edges", "NMR"): 6,
    }


def test_replay_and_credit_do_not_execute_upstream_methods(case):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("comparison"), allomt.attribution():
        tables = case.compare(DATA, True)
        bib = ackredit.get_attribution().report("bibtex")
    for name, rows in tables.items():
        assert [{k: str(v) for k, v in r.items()} for r in rows] == read(
            HERE / f"{name}.csv"
        )
    assert bib.count("@") == 6
    assert "10.1016/j.neuroimage.2015.12.012" in bib and "10.51628/001c.27664" in bib
    for path in MOTION, PRIOR, HERE / "partitions.csv", REPORTER:
        assert hashlib.sha256(path.read_bytes()).hexdigest() in bib
    assert all(
        x not in bib
        for x in ("NetworkX", "MolSysMT", "10.1063/5.0138175", "10.1002/prot.340110305")
    )


def test_reporter_counts_ties_and_disjoint_selections(case, tmp_path):
    crystal, nmr = case.reporter(REPORTER)
    assert crystal["all_four_decrease"] == 30450 and nmr["all_four_decrease"] == 6244
    assert crystal["both_decrease"] == 31101 and nmr["both_decrease"] == 14571
    rows = read(REPORTER)
    for row in rows:
        row["full"] = "0.500000000" if row["system"] == "pdz2-apo" else "0.000000000"
    case.write_tables(
        tmp_path, {"control": rows, "missing": rows[:-1], "repeat": rows + rows[:1]}
    )
    stable, same = case.reporter(tmp_path / "control.csv")
    assert (
        stable["all_four_decrease"]
        == stable["both_decrease"]
        == stable["splits"]
        == 31752
    )
    assert (
        stable["any_tie"] == 0
        and stable["minimum"] == stable["maximum"] == "-0.5000000000"
    )
    assert same["any_tie"] == same["splits"] == 31752 and same["both_decrease"] == 0
    for name in ("missing", "repeat"):
        with pytest.raises(ValueError):
            list(case.reporter(tmp_path / f"{name}.csv"))


def test_fail_on_malformed_inputs(case, tmp_path):
    panel = case.read_motion(MOTION)
    rows = read(HERE / "partitions.csv")
    case.write_tables(
        tmp_path,
        {
            "missing": rows[1:],
            "control": rows[:-1],
            "duplicate": rows + rows[-1:],
            "edges": [dict(rows[0], edges=999), *rows[1:]],
            "members": [dict(rows[0], membership="0 1 2"), *rows[1:]],
        },
    )
    for source in tmp_path.glob("*.csv"):
        with pytest.raises(ValueError):
            case.read_partitions(panel, PRIOR, source)
    with gzip.open(MOTION, "rt") as f:
        raw = f.readlines()
    fields = raw[1].split(",")
    for extra in ([], [raw[1], raw[1]], [",".join([*fields[:4], "0", *fields[5:]])]):
        path = tmp_path / "bad.gz"
        with gzip.open(path, "wt") as f:
            f.writelines([raw[0], *extra, *raw[2:]])
        with pytest.raises(ValueError):
            case.read_motion(path)


def test_synthetic_trajectories_select_contacts_on_a_and_keep_b_weights(
    case, monkeypatch
):
    ackredit = pytest.importorskip("ackredit")
    pytest.importorskip("molsysmt")
    pytest.importorskip("elastnetmt")
    import measure_pdz2_contrast as live

    nodes = (0, 1)
    monkeypatch.setattr(live, "NODES", nodes)
    monkeypatch.setattr(live, "PAIRS", (nodes,))
    samples = {}
    for cutoff, s in product(live.CUTOFFS, live.SYSTEM_LABELS):
        runs = []
        for r in case.RUNS:
            cov = 0.25 if r % 2 else -0.125
            counts = 3 if r % 2 or cutoff == live.CUTOFFS[1] else 0
            runs.append(
                allomt.MotionRun(
                    f"{s} {r}", 4, nodes, ((0.5, cov), (cov, 0.5)), {nodes: counts}
                )
            )
        samples[cutoff, s, "all"] = runs
    with ackredit.session("motion"), allomt.attribution():
        odd, first, staggered = live.observations(samples, True)
        bib = ackredit.get_attribution().report("bibtex")
    assert odd[3] == "7 angstrom" and first[3] == staggered[3] == "8 angstrom"
    assert odd[4:] == pytest.approx((0.5,) * 4 + (-0.25,) * 4)
    assert first[4:] == pytest.approx((0.2,) * 4 + (0.05,) * 4)
    assert bib.count("@") == 1 and "10.1002/prot.340110305" in bib
    assert "10.51628" not in bib and "NetworkX" not in bib
    runs.pop()
    with pytest.raises(ValueError, match="incomplete"):
        list(live.observations(samples))


def test_community_graph_credit_stops_before_scoring(case, monkeypatch):
    ackredit = pytest.importorskip("ackredit")
    pytest.importorskip("networkx")
    import _pdz2_contrast as design
    import compare_pdz2_motion as prior
    import partition_pdz2_contrast as graph

    # Restrict the real triangle to the first three residues for a cheap graph check.
    nodes = (0, 1, 2)
    for module in (prior, graph):
        monkeypatch.setattr(module, "NODES", nodes)
    monkeypatch.setattr(prior, "REPORTER", (0, 2))
    monkeypatch.setattr(
        graph,
        "contacts",
        lambda p, c: tuple((i, j) for i, j in design.contacts(p, c) if j < 3),
    )
    with ackredit.session("communities"), allomt.attribution():
        rows = graph.partitions(MOTION, True)
        bib = ackredit.get_attribution().report("bibtex")
    assert len(rows) == 72 and sum(r["system"] == "contacts" for r in rows) == 8
    assert (
        bib.count("@") == 8 and hashlib.sha256(MOTION.read_bytes()).hexdigest() in bib
    )
    assert "10.1063/5.0138175" in bib and "NetworkX" in bib
    assert all(
        x not in bib
        for x in (
            "10.51628",
            "10.1016/j.neuroimage",
            "10.1002/prot.340110305",
            "ElastNetMT",
        )
    )
