"""Regression tests for the outcome-free structural screen."""

import json
from pathlib import Path
from runpy import run_path

import pytest

_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def study():
    return run_path(str(_ROOT / "examples/screen_sthk.py"))


def test_all_camp_donors_are_direct_even_in_inter_subunit_pairs(study):
    report = study["run"]()
    assert report["unit"] == "angstrom"
    assert report["new_pairs_clear_in_bound_copies"] == []
    assert report["spring_cutoffs"] == [12, 14]
    assert report["contact_cutoff"] == 4.5
    entries = {
        code: record
        for code, record in report["bound"].items()
        if record["ligand"] == "CMP"
    }
    assert set(entries) == {
        "6CJU",
        "9NWK",
        "7RSH",
        "7RTJ",
        "35VC",
        "10RX",
        "8VT9",
        "4D7T",
    }
    sites = [s for entry in entries.values() for s in entry["sites"].values()]
    assert len(sites) == 30
    assert sum(s["416"] is None for s in sites) == 20
    ca = [s["361"]["ca_min"] for s in sites]
    assert min(ca) == 10.365937 and max(ca) == 11.155861
    assert all(s["361"]["contacts"] == 0 for s in sites)
    for code, entry in entries.items():
        (reporter,) = entry["reporters"]
        assert reporter["positions"] == [361, 416]
        for cutoff in ("12", "14"):
            pairs = reporter["by_cutoff"][cutoff]
            assert pairs == {
                "intra": {"direct": 2 if code == "4D7T" else 4},
                "inter": {"direct": 2 if code == "4D7T" else 12},
            }


def test_closed_is_occupied_and_references_lack_the_acceptor(study):
    report = study["run"]()
    references = report["missing_reference_sites"]
    assert set(references) == {"6CJQ", "9NWJ", "4AKE", "1OMP"}
    for code in ("6CJQ", "9NWJ"):
        assert references[code] == dict.fromkeys("ABCD", [416])
    bound = report["bound"]
    assert bound["7RSH"]["sites"]["A"]["416"]["springs"] == [0, 0]
    assert min(bound["7RTJ"]["sites"]["A"]["416"]["springs"]) > 0
    assert {code for code, entry in bound.items() if entry["ligand"] == "PCG"} == {
        "4D7S",
        "6CJT",
    }


def test_adenylate_kinase_copies_and_alternatives(study):
    adk = study["run"]()["bound"]["1AKE"]
    assert adk["ligand"] == "AP5"
    assert set(adk["sites"]) == {"A.A", "A.B", "B"}
    for row in adk["sites"].values():
        assert row["142"]["springs"] == [0, 0]
        assert row["203"]["ca_min"] < 7.5
        assert min(row["203"]["springs"]) > 0


def test_mbp_geometry_controls_agree_with_the_previous_study(study):
    result = study["run"]()
    old = json.loads(
        (_ROOT / "devguide/validation/mbp_probe_mechanics.json").read_bytes()
    )
    mbp = result["bound"]["1ANF"]
    for n, d in old["clearances"]:
        assert mbp["sites"]["A"][str(n)]["ca_min"] == d
    clear, excluded = mbp["reporters"]
    assert clear["positions"] == [322, 278] and excluded["positions"] == [295, 211]
    for cutoff in ("12", "14"):
        assert clear["by_cutoff"][cutoff] == {"intra": {"clear": 1}}
        assert excluded["by_cutoff"][cutoff] == {"intra": {"direct": 1}}


def test_contact_cutoff_and_partial_coverage_are_independent(study):
    decision = study["_decision"]
    clear = {"contacts": 0, "springs": [0, 0]}
    contact = {"contacts": 1, "springs": [0, 0]}
    edge = {"contacts": 0, "springs": [0, 1]}
    assert decision(clear, contact, 0, complete=True) == "direct"
    assert decision(edge, clear, 0, complete=True) == "clear"
    assert decision(edge, None, 0, complete=True) == "unresolved"
    assert decision(edge, None, 1, complete=False) == "direct"
    assert decision(clear, clear, 0, complete=False) == "unresolved"
    rows = {"A": {"1": clear, "2": clear}, "B": {"1": clear, "2": contact}}
    assert study["_pairs"](rows, [1, 2], "tetramer", 0)["inter"] == {
        "direct": 1,
        "clear": 1,
    }
    assert study["_pairs"](rows, [1, 2], "subunit", 0)["inter"] == {"unresolved": 2}


def test_inconsistent_inputs_cannot_establish_separation(study):
    read = study["_read"]
    plan = read("protocol", study["_PLAN"])
    data = read("observations", study["_OBSERVATIONS"])
    with pytest.raises(ValueError, match="unit"):
        study["_screen"](plan, dict(data, unit="nm"))
    row = data["structures"]["6CJU"]["A"]["361"]
    row[-1] = [0, 0]
    with pytest.raises(ValueError, match="measurements"):
        study["_screen"](plan, data)
    del data["structures"]["6CJU"]["B"]
    with pytest.raises(ValueError, match="map"):
        study["_screen"](plan, data)
    with pytest.raises(ValueError, match="unexpected"):
        read("observations", study["_PLAN"])
