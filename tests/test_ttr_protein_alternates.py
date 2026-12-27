"""Check residue identity, partial labels and recovery sensitivity in #42."""

from pathlib import Path
from runpy import run_path

import pytest

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture
def replay(monkeypatch):
    monkeypatch.syspath_prepend(str(_EXAMPLES))
    return run_path(str(_EXAMPLES / "replay_ttr_protein_alternates.py"))


def test_complete_location_requires_every_variable_atom(replay):
    names = {"CA": 0, "CB": 1, "OG": 2}
    sites = {
        0: {"location_id": ["A", "C", "D"], "atom_id": ["1", "2", "3"]},
        1: {"location_id": ["A", "B", "D"], "atom_id": ["4", "5", "6"]},
        2: {"location_id": ["A", "B", "D"], "atom_id": ["7", "8", "9"]},
    }
    label, missing = replay["_label_atoms"](names, sites, ["3", "6", "9"])
    assert label == "D"
    assert missing == {"A": [], "B": ["CA"], "C": ["CB", "OG"], "D": []}
    with pytest.raises(ValueError, match="inconsistent primary"):
        replay["_label_atoms"](names, sites, ["1", "6", "9"])


def test_contacts_can_enter_on_the_other_copy_and_incomplete_labels_never_score(replay):
    site = {
        "residue": ["A", "13", "MET"],
        "copy": "A-2",
        "primary": "A",
        "locations": {
            "A": {"absent": [], "by_pose": {"C_A": [3.2, 5]}},
            "B": {"absent": [], "by_pose": {"C_A": [5, 4]}},
            "C": {"absent": ["CA"], "by_pose": {"C_A": [3, 3]}},
        },
    }
    anchor = {
        "distance": 4,
        "reference_groups": [["A", "13", "MET"], ["A", "17", "LEU"]],
    }
    assert replay["_reference"](site, "B", "C_A", anchor) == {
        ("A-2", "13", "MET"),
        ("A", "17", "LEU"),
    }
    with pytest.raises(ValueError, match="incomplete"):
        replay["_reference"](site, "C", "C_A", anchor)
    with pytest.raises(ValueError, match="primary residue"):
        replay["_reference"](site, "B", "C_A", anchor | {"reference_groups": []})


def test_count_every_substitution_and_keep_the_four_angstrom_switch(replay):
    report = replay["run"]()
    assert report["family"] == "transthyretin" and report["candidate_count"] == 30
    assert len(report["primary"]) == 4
    trials = report["alternatives"]
    assert len(trials) == 24 and len({tuple(t["residue"]) for t in trials}) == 23
    assert report["comparison_count_per_distance"] == 96
    assert sum(bool(t["changes"]) for t in trials) == 3
    assert [x["location"] for x in report["excluded_partial_labels"]] == ["B", "C"]
    assert [x["distance"] for x in report["summary"]] == [3.5, 4, 4.5]
    assert [x["contact_changes"] for x in report["summary"]] == [2, 0, 4]
    assert [x["switch_across_all_positions"] for x in report["summary"]] == [0, 24, 0]
    assert all(not x["unresolved"] for x in report["summary"])
    assert [
        [r["top_k_changes"] for r in row["rules"]] for row in report["summary"]
    ] == [[2, 2, 2, 2, 2], [0, 0, 0, 0, 0], [2, 2, 2, 0, 0]]


def test_met13_exposes_a_tie_while_ser117_selects_the_small_pocket(replay):
    results = replay["run"]()["alternatives"]
    changed = {
        (tuple(t["residue"]), t["location"]): t["changes"]
        for t in results
        if t["changes"]
    }
    met = changed[("A", "13", "MET"), "B"]
    assert [c["pose"] for c in met] == ["C_A", "C_B"]
    for change in met:
        assert change["distance"] == 4.5 and len(change["removed"]) == 1
        row = change["result"]
        assert [r["best_rank"] for r in row["rules"]] == [3, 3, 3, 4, None]
        assert set(row["rules"][0]["matched_sites"]) == {"POC-3", "POC-4"}
        assert {
            h["jaccard"]
            for h in row["positive_overlaps"]
            if h["site_id"] in ("POC-3", "POC-4")
        } == {2 / 3}
    assert all(
        not c["versus_primary"][0]["pockets_changed"]
        for c in changed[("B", "13", "MET"), "B"]
    )
    ser = changed[("B", "117", "SER"), "D"]
    assert [c["pose"] for c in ser] == ["D_A", "D_B"]
    for change in ser:
        assert change["distance"] == 3.5 and len(change["removed"]) == 2
        row = change["result"]
        assert len(row["reference_groups"]) == 2
        assert all(
            r["matched_sites"] == ("POC-25",) and r["outcome"] == "rank_miss"
            for r in row["rules"]
        )
        assert all(r["top_k_changed"] for r in change["versus_primary"])


def test_reject_wrong_distance_unit_or_changed_baseline(replay, monkeypatch):
    with pytest.raises(ValueError, match="angstroms"):
        replay["_inventory"](
            {"unit": "nm"}, {"contact_distances": {"unit": "angstrom"}}
        )
    monkeypatch.setattr(replay["poses"], "run", lambda **kwargs: {})
    with pytest.raises(ValueError, match="tafamidis report changed"):
        replay["run"]()
