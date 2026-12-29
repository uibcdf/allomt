"""Reproduce the PDZ2 comparison in devguide/pdz2_motion.md."""

import csv
import os
from contextlib import closing
from itertools import combinations, product
from pathlib import Path
from statistics import fmean

import pytest

import allomt

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "devguide/validation/pdz2_motion"


@pytest.fixture
def case(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "examples"))
    import summarize_pdz2_motion

    return summarize_pdz2_motion


def table(name):
    with (TABLES / f"{name}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_reporter_signs_by_run_and_offset(case):
    md, gnm = case.read_panel(TABLES)
    assert len(md) == 40 and len(gnm) == 320
    assert sum(float(r["full"]) > 0 for r in md.values()) == 30
    assert sum(float(r["first"]) * float(r["second"]) < 0 for r in md.values()) == 14
    assert [
        k for k, r in md.items() if float(r["full"]) * float(r["omit_fit"]) < 0
    ] == [("pdz2-apo", 10)]
    assert all(
        r["outside_panel"] == "1" and r["contact"] == "0" and int(r["springs"]) > 0
        for r in gnm.values()
    )
    for key, cutoff in product(md, case.CUTOFFS):
        means = [float(gnm[*key, cutoff, offset, 2]["gnm"]) for offset in case.OFFSETS]
        assert fmean(means) < 0
    # Check cutoff reversals on the same instantaneous geometry.
    for factor, count, large in [(0.5, 42, 15), (2, 30, 10)]:
        pairs = [
            tuple(
                float(gnm[*key, c, offset, factor]["difference"]) for c in case.CUTOFFS
            )
            for key, offset in product(md, case.OFFSETS)
        ]
        assert sum(x * y < 0 for x, y in pairs) == count
        assert sum(x * y < 0 and min(abs(x), abs(y)) > 1e-4 for x, y in pairs) == large
        assert max(abs(x) for p in pairs for x in p) < 0.00149


@pytest.mark.parametrize(
    "field,value",
    [
        ("offset", "450"),
        ("outside_panel", "0"),
        ("contact", "1"),
        ("springs", "0"),
        ("springs", "99"),
        ("gnm", "nan"),
        ("difference", "0.5"),
    ],
)
def test_reject_invalid_snapshot_controls(case, tmp_path, field, value):
    (tmp_path / "motion.csv").write_bytes((TABLES / "motion.csv").read_bytes())
    rows = table("stiffness")
    rows[0][field] = value
    with (tmp_path / "stiffness.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    with pytest.raises(ValueError):
        list(case.contrasts(tmp_path))


def test_run_contrasts_and_unpaired_omissions(case):
    saved = table("contrasts")
    assert list(case.contrasts(TABLES)) == saved
    md, _ = case.read_panel(TABLES)
    for family, (free, peptide) in case.SYSTEMS.items():
        results = [r for r in saved if r["start"] == family]
        obs, alt = results[:2]
        assert all(float(obs[k]) < 0 for k in ("contrast", "early", "late"))
        assert float(alt["contrast"]) < 0
        a, b = (
            [float(md[s, i]["full"]) for i in range(1, 11)] for s in (free, peptide)
        )
        omissions = {
            (i + 1, j + 1): fmean(b[:j] + b[j + 1 :]) - fmean(a[:i] + a[i + 1 :])
            for i, j in product(range(10), repeat=2)
        }
        assert float(obs["omit_min"]) == pytest.approx(
            min(omissions.values()), rel=0, abs=1e-9
        )
        assert float(obs["omit_max"]) == pytest.approx(
            max(omissions.values()), rel=0, abs=1e-9
        )
        assert {p for p, v in omissions.items() if v > 0} == (
            {(1, 5)} if family == "NMR" else set()
        )
        gnms = [r for r in results if r["method"] == "GNM"]
        assert [float(r["contrast"]) > 0 for r in gnms] == [family == "NMR", False]


def test_live_motion_control_with_nondefault_units(case):
    root, refdir = os.getenv("ALLOMT_PDZ2_MD"), os.getenv("ALLOMT_PDZ2_STRUCTURES")
    if not root or not refdir:
        pytest.skip("Set ALLOMT_PDZ2_MD and ALLOMT_PDZ2_STRUCTURES for the live replay")
    import ackredit
    import elastnetmt as enm
    import measure_pdz2_motion as app
    import molsysmt as msm
    import numpy as np
    import pyunitwizard as puw

    with closing(app.verified_runs(Path(root), Path(refdir))) as it:
        system, run, xyz, _ = next(it)
    assert (system, run) == ("pdz2-apo", 1)
    src = msm.convert(str(Path(refdir) / "7QCX.pdb"), to_form="molsysmt.MolSys")
    ca = msm.extract(src, selection='atom_name=="CA"', structure_indices=[0])
    with (
        puw.context(standard_units=["angstrom", "fs"]),
        ackredit.session("motion"),
        allomt.attribution(),
        enm.attribution(),
    ):
        contacts, relative, checks = app.sample(xyz, ca, "pdz2-apo 1")
        motion = allomt.build_motion_network(
            [allomt.MotionRun("1", 1800, app.NODES, relative, contacts["7 angstrom"])],
            reference=app.REFERENCE,
            min_contact_fraction=0.75,
            provenance="live check",
        )
        assert motion.attribution["status"] == "recorded"
        # Independent direct displacement product on the same fitted atoms.
        aligned = msm.structure.least_rmsd_fit(
            app.structures(xyz),
            selection_fit="all",
            reference_molecular_system=ca,
            reference_selection_fit="all",
            **app.CPU,
        )
        x = puw.get_value(msm.get(aligned, coordinates=True), to_unit="angstrom")
        x = x - x.mean(axis=0)
        dot = np.einsum("tix,tjx->ij", x, x)
        np.testing.assert_allclose(relative, dot / np.trace(dot), atol=1e-10, rtol=0)
        samples = {f"{system} {run} {i}": xyz[i] for i in case.OFFSETS}
        responses = list(app.scan_geometry(ca, samples, True))
        app.credit(ackredit)
        bib = ackredit.get_attribution().report("bibtex")
    assert len(contacts["7 angstrom"]) == 548 and len(contacts["8 angstrom"]) == 694
    expected = table("motion")[0]
    for key, value in {**checks, "full": motion.model.correlations[37][71]}.items():
        assert value == pytest.approx(float(expected[key]), rel=0, abs=2e-8)
    _, saved = case.read_panel(TABLES)
    assert len(responses) == 8
    for r in responses:
        obs = saved[system, run, r["cutoff"], int(r["offset"]), r["factor"]]
        for k in ("gnm", "perturbed", "difference"):
            assert float(obs[k]) == pytest.approx(float(r[k]), rel=0, abs=2e-9)
    assert bib.count("@") == 16
    for doi in (
        "10.1002/prot.340110305",
        "10.1364/JOSAA.4.000629",
        "10.1107/S0108767388010128",
        "10.1080/14786440109462720",
        "10.1371/journal.pbio.1001651",
        "10.1016/S1359-0278(97)00024-2",
        "10.2210/pdb7QCX/pdb",
        "10.5061/dryad.3r2280gf2",
    ):
        assert bib.count("doi = {" + doi + "}") == 1
    assert "10.1063/5.0138175" not in bib and "NetworkX" not in bib
    assert "Kabsch" not in bib


def test_consensus_from_membership_without_reusing_community_ids(case):
    import compare_pdz2_motion as replay

    observations = table("partitions")
    assignments = {}
    for row in observations:
        key = row["system"], row["cutoff"], row["tie"]
        groups = tuple(map(int, row["membership"].split()))
        assert len(groups) == 96
        assert len(set(groups)) == int(row["communities"])
        assert groups[37] != groups[71] and row["lysines_together"] == "0"
        assignments[key] = groups
    settings = tuple(product(case.CUTOFFS, ("first", "last")))
    assert len(assignments) == len(observations) == 20
    directed = {}
    for result in table("consensus"):
        family = result["start"]
        free, peptide = case.SYSTEMS[family]
        counts = {key: 0 for key in replay.CLASSES}
        for i, j in combinations(range(96), 2):
            signs = set()
            for cut, tie in settings:
                before, after = (assignments[s, cut, tie] for s in (free, peptide))
                signs.add((after[i] == after[j]) - (before[i] == before[j]))
            if signs == {1} or signs == {-1}:
                name = "joined" if 1 in signs else "separated"
                directed.setdefault((i + 1, j + 1), {})[family] = name
            elif signs == {0}:
                name = "unchanged"
            elif 1 in signs and -1 in signs:
                name = "opposed"
            else:
                name = "intermittent"
            counts[name] += 1
            if (i, j) == (37, 71):
                assert result["lysines"] == name == "unchanged"
        assert {k: int(result[k]) for k in replay.CLASSES} == counts
    saved = {
        (int(r["i"]), int(r["j"])): {k: r[k] for k in case.SYSTEMS if r[k]}
        for r in table("unanimous")
    }
    assert saved == directed and len(saved) == 102
    both = {pair for pair, entry in directed.items() if len(entry) == 2}
    assert both == {(i, 57) for i in range(1, 7)} | {(57, 90)}
    assert all(directed[p] == {"crystal": "separated", "NMR": "joined"} for p in both)


def test_common_contacts_are_nested_and_have_identical_weights(case):
    import compare_pdz2_motion as replay

    rows = table("edges")
    ref = allomt.ReceptorContext("case", "CA", tuple(range(96)))
    graphs = replay.models(rows, ref)
    for c, n in zip(case.CUTOFFS, (281, 361), strict=True):
        assert len({m.contacts for m in graphs[c].values()}) == 1
        assert all(
            len(m.contacts) == n and (37, 71) not in m.contacts
            for m in graphs[c].values()
        )
    for field, value in (
        ("min_occupancy", "0.74"),
        ("cutoff", "7 nm"),
        ("pdz2-apo", "nan"),
        ("i", "0"),
    ):
        with pytest.raises(ValueError):
            replay.models([{**rows[0], field: value}, *rows[1:]], ref)
    for bad in (
        rows[1:],
        rows + rows[:1],
        [{**rows[0], "pdz2-apo": "0.01"}, *rows[1:]],
    ):
        with pytest.raises(ValueError):
            replay.models(bad, ref)


def test_small_replay_credits_only_graph_operations(case, monkeypatch, tmp_path):
    import compare_pdz2_motion as replay

    ackredit = pytest.importorskip("ackredit")
    # Exercise the same graph path on a connected three-node subset.
    monkeypatch.setattr(replay, "NODES", tuple(range(3)))
    monkeypatch.setattr(replay, "REPORTER", (0, 2))
    selected = [r for r in table("edges") if int(r["j"]) <= 3]
    path = tmp_path / "edges.csv"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=selected[0])
        writer.writeheader()
        writer.writerows(selected)
    with ackredit.session("graph only"), allomt.attribution():
        result = replay.replay(path, True)
        bib = ackredit.get_attribution().report("bibtex")
    assert len(result["partitions"]) == 20
    assert bib.count("@") == 10
    assert "NetworkX" in bib and "10.1063/5.0138175" in bib and "sha256:" in bib
    assert not any(
        x in bib
        for x in (
            "ElastNetMT",
            "MolSysMT",
            "10.1002/prot.340110305",
            "10.1371/journal.pbio.1001651",
            "10.5061/dryad.3r2280gf2",
        )
    )
