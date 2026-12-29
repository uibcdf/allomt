"""Check the evidence tables in devguide/conformer_stiffness.md and a live replay."""

import csv
import os
from collections import Counter
from itertools import product
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def table(name):
    with (
        ROOT / "devguide/validation/conformer_stiffness" / f"{name}.csv"
    ).open() as stream:
        return list(csv.DictReader(stream))


def test_pdz2_signs_are_matched_by_model_within_each_entry():
    data = table("pdz2")
    cells = {
        (r["pdb"], int(r["model"]), int(r["cutoff_angstrom"]), float(r["factor"])): r
        for r in data
    }
    codes = ("7QCX", "7QCY")
    assert len(cells) == len(data) == 320
    assert set(cells) == set(product(codes, range(1, 41), (7, 8), (0.5, 2)))
    for (code, model, cutoff, factor), row in cells.items():
        assert row["outside_panel"] == "1" and row["contact"] == "0"
        assert float(row["ca_angstrom"]) > cutoff
        assert float(row["difference"]) == pytest.approx(
            float(row["after"]) - float(row["before"]), abs=1.1e-9
        )
        assert row["before"] == cells[code, model, cutoff, 0.5]["before"]
        for key in ("ca_angstrom", "nz_angstrom"):
            assert row[key] == cells[code, model, 7, 0.5][key]
    # Counts in order ++, +-, -+, --, comparing 7 to 8 angstrom.
    for code, factor, expected in (
        ("7QCX", 0.5, (7, 3, 14, 16)),
        ("7QCX", 2, (26, 9, 3, 2)),
        ("7QCY", 0.5, (6, 14, 10, 10)),
        ("7QCY", 2, (17, 11, 11, 1)),
    ):
        outcomes = Counter(
            tuple(float(cells[code, i, c, factor]["difference"]) > 0 for c in (7, 8))
            for i in range(1, 41)
        )
        assert (
            tuple(outcomes[key] for key in product((True, False), repeat=2)) == expected
        )
    assert all(0 < abs(float(r["difference"])) < 0.00121 for r in data)
    # Exploratory magnitude check for the 22 sign changes in the bound entry.
    deltas = [
        tuple(float(cells["7QCY", i, c, 2]["difference"]) for c in (7, 8))
        for i in range(1, 41)
    ]
    assert sum(a * b < 0 and min(abs(a), abs(b)) > 1e-4 for a, b in deltas) == 2
    for name, disjoint in (("ca_angstrom", True), ("nz_angstrom", False)):
        apo, bound = (
            {float(r[name]) for r in data if r["pdb"] == code} for code in codes
        )
        assert len(apo) == len(bound) == 40
        assert (max(apo) < min(bound)) is disjoint


def test_villin_community_response_is_specific_to_frame_zero():
    rows = table("villin")
    assert len(rows) == 120
    assert {
        (r["sample"], int(r["group_index"]), float(r["factor"])) for r in rows
    } == set(product([f"villin frame {i}" for i in range(20)], (6, 18, 30), (0.5, 2)))
    for group, factor, counts in (
        ("18", "2.0", (1, 12, 5, 2)),
        ("30", "0.5", (1, 15, 3, 1)),
    ):
        effects = [
            r for r in rows if (r["group_index"], r["factor"]) == (group, factor)
        ]
        assert {r["reporter_outside"] for r in effects} == {"1"}
        outcomes = Counter(r["reporter_change"] for r in effects)
        assert (
            tuple(
                outcomes[key]
                for key in ("joined", "unchanged", "intermittent", "opposed")
            )
            == counts
        )
        assert [r["sample"] for r in effects if r["reporter_change"] == "joined"] == [
            "villin frame 0"
        ]


def test_trp_cage_is_a_structural_control():
    rows = table("trp_cage")
    assert len(rows) == 16
    assert {r["sample"] for r in rows} == {f"1L2Y model {i}" for i in (1, 13, 26, 38)}
    changed = [r for r in rows if int(r["joined"]) or int(r["separated"])]
    assert len(changed) == 1
    assert (changed[0]["sample"], changed[0]["group_index"], changed[0]["factor"]) == (
        "1L2Y model 1",
        "4",
        "0.5",
    )
    assert changed[0]["outside_separated"] == changed[0]["separated"] == "2"
    assert all(not r["reporter_change"] for r in rows)


def test_pdz2_community_changes_and_signed_correlations_are_distinct():
    rows = table("pdz2_communities")
    assert len(rows) == 4
    assert all(r["reporter_outside"] == "1" and r["group_index"] == "8" for r in rows)
    joined = {
        (r["sample"], r["factor"]) for r in rows if r["reporter_change"] == "joined"
    }
    assert joined == {("7QCX model 1", "2.0"), ("7QCY model 1", "0.5")}
    differences = [
        float(r["difference"])
        for r in table("pdz2")
        if r["cutoff_angstrom"] == "7"
        and (r["pdb"] + " model " + r["model"], r["factor"]) in joined
    ]
    assert len(differences) == 2 and max(differences) < 0


def test_live_pdz2_replay_and_source_credit(monkeypatch, tmp_path):
    structures = os.environ.get("ALLOMT_PDZ2_STRUCTURES")
    if not structures:
        pytest.skip("Set ALLOMT_PDZ2_STRUCTURES to the 7QCX and 7QCY directory")
    import ackredit
    import elastnetmt

    import allomt

    monkeypatch.syspath_prepend(str(ROOT / "examples"))
    import replay_conformer_stiffness as case

    path = tmp_path / "7QCX.pdb"
    path.write_text("wrong version")
    with pytest.raises(ValueError, match="digest"):
        case.rows("pdz2", tmp_path)
    with ackredit.session("PDZ2"), allomt.attribution(), elastnetmt.attribution():
        observations = case.rows("pdz2", Path(structures), recording=True)
        case.credit_inputs(ackredit, "pdz2")
        captured = ackredit.get_attribution()
        bib = captured.report("bibtex")
        records = captured.to_dict()
    for expected, actual in zip(table("pdz2"), observations, strict=True):
        for k, v in expected.items():
            if k in ("ca_angstrom", "nz_angstrom", "before", "after", "difference"):
                assert float(actual[k]) == pytest.approx(
                    float(v), abs=2e-6 if "angstrom" in k else 2e-9, rel=0
                )
            else:
                assert str(actual[k]) == v
    assert bib.count("@") == 8
    for doi in (
        "10.2210/pdb7QCX/pdb",
        "10.2210/pdb7QCY/pdb",
        "10.1038/s41467-022-33687-x",
        "10.1371/journal.pone.0265194",
        "10.1371/journal.pbio.1001651",
        "10.1016/S1359-0278(97)00024-2",
    ):
        assert bib.count("doi = {" + doi + "}") == 1
    assert "ElastNetMT" in bib and "MolSysMT" in bib
    assert not any(
        text in bib for text in ("NetworkX", "10.1073/pnas.122653799", "1L2Y", "villin")
    )
    assert {
        use["item_id"] for use in records["uses"] if "data_source" in use["roles"]
    } == {s["id"] for s in case.sources("pdz2")}
