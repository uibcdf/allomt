"""Guard the paired structural sensitivity study in AlloMT #39."""

from pathlib import Path
from runpy import run_path

import pytest

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture
def replay(monkeypatch):
    monkeypatch.syspath_prepend(str(_EXAMPLES))
    return run_path(str(_EXAMPLES / "replay_interface_distance.py"))


def test_all_distances_keep_the_same_four_families_and_pockets(replay):
    report = replay["run"]()
    assert report["distance_unit"] == "angstrom"
    assert tuple(report["cases"]) == ("trpr", "cap", "hb", "ttr")
    assert tuple(report["controls"]) == ("gpb", "glun1_glun2a", "glua2", "tctim")
    for i in range(3):
        assert (
            sum(c["distances"][i]["candidate_count"] for c in report["cases"].values())
            == 130
        )
    for case in (report["cases"] | report["controls"]).values():
        rows = case["distances"]
        inner, anchor, outer = [set(map(tuple, r["reference_groups"])) for r in rows]
        assert inner <= anchor <= outer
        assert anchor - inner == set(map(tuple, case["contacts_removed"]))
        assert outer - anchor == set(map(tuple, case["contacts_added"]))
        assert all(row["eligible_mappings"] for row in rows)
    summaries = report["primary_only"]
    assert len(summaries) == 15
    for distance, expected in (
        (3.5, [3, 3, 3, 3, 2]),
        (4, [3, 3, 3, 2, 1]),
        (4.5, [2, 2, 2, 2, 1]),
    ):
        rows = [s for s in summaries if s["distance"] == distance]
        assert [s["min_subunit_recall"] for s in rows] == [0, 0.25, 0.5, 0.75, 1]
        for row, successes in zip(rows, expected, strict=True):
            assert row["summary"]["cases"] == tuple(report["cases"])
            (geometry,) = row["summary"]["methods"]
            assert geometry["resolved_references"] == 4
            assert geometry["recovery_fraction"] == successes / 4


def test_hemoglobin_has_only_single_side_hits_at_every_distance(replay):
    hb = replay["run"]()["cases"]["hb"]
    assert hb["contacts_removed"] == []
    assert hb["contacts_added"] == [["B", "286", "HIS"]]
    assert hb["distances"][2]["hits_on_added_contacts"] == []
    for row in hb["distances"]:
        assert row["best_attainable_minimum"] == 0
        assert {h["site_id"] for h in row["positive_overlaps"]} == {
            "POC-20",
            "POC-33",
            "POC-43",
        }
        assert all(r["outcome"] == "not_detected" for r in row["rules"])


def test_transthyretin_rank_switch_and_residue_attribution(replay):
    ttr = replay["run"]()["cases"]["ttr"]
    inner, anchor, outer = ttr["distances"]
    assert [len(d["reference_groups"]) for d in ttr["distances"]] == [4, 13, 19]
    assert [[d["rules"][i]["best_rank"] for i in (0, 3)] for d in ttr["distances"]] == [
        [3, 3],
        [3, 4],
        [4, 4],
    ]
    assert anchor["rules"][0]["weakest_winning_side"] == 5 / 7
    assert anchor["rules"][3]["weakest_winning_side"] == 5 / 6
    assert inner["versus_anchor"][3]["outcome_changed"]
    assert not outer["versus_anchor"][3]["pockets_changed"]
    assert outer["versus_anchor"][0]["rank_changed"]
    hits = {
        (h["mapping"], h["site_id"]): set(map(tuple, h["groups"]))
        for h in outer["hits_on_added_contacts"]
    }
    assert hits["direct", "POC-4"] == set(map(tuple, ttr["contacts_added"]))
    assert hits["exchange_ab", "POC-3"] == {("A", "109", "ALA"), ("A-2", "109", "ALA")}


def test_detection_rank_and_control_changes_are_distinct(replay):
    report = replay["run"]()
    cap = report["cases"]["cap"]["distances"]
    assert [d["rules"][-1]["outcome"] for d in cap] == [
        "rank_miss",
        "not_detected",
        "not_detected",
    ]
    assert cap[0]["rules"][-1]["best_rank"] == 35
    gpb = report["controls"]["gpb"]["distances"]
    assert [d["rules"][1]["best_rank"] for d in gpb] == [14, 25, 25]
    assert gpb[0]["versus_anchor"][1]["winning_pairs_changed"]
    assert not gpb[0]["versus_anchor"][1]["outcome_changed"]
    tim = report["controls"]["tctim"]
    assert tim["contacts_removed"] == [["A", "75", "PHE"]]
    assert all(
        r["matched_sites"] == ("POC-1",) for d in tim["distances"] for r in d["rules"]
    )


def test_missing_side_and_unmapped_additional_side_are_unresolved(replay):
    protocol = replay["bts"]._pinned(
        replay["_DATA"] / "interface_distance_protocol.json", replay["_PROTOCOL_SHA"]
    )
    case, data = replay["_inputs"](protocol)["hb"]
    anchor = case["reference_groups"]
    retained = [g for g in anchor if g[0] == "B"]
    missing, _ = replay["_score"](case, data, retained, protocol, "control")
    assert missing["reference_groups"] == retained
    assert missing["missing_subunits"] == ["D"]
    assert missing["required_subunits"] == {}
    augmented = data | {
        "target_groups": data["target_groups"]
        + [["A", "1", "VAL", None], ["C", "1", "VAL", None]]
    }
    expanded, _ = replay["_score"](
        case, augmented, anchor + [["A", "1", "VAL"]], protocol, "control"
    )
    assert expanded["additional_subunits"] == ["A"]
    assert expanded["coverage_by_subunit"]["direct"]["A"] == 0
    original, _ = replay["_score"](case, data, anchor, protocol, "control")
    for row in (missing, expanded):
        assert all(r["outcome"] == "reference_unresolved" for r in row["rules"])
        assert replay["_paired"](original, row) is None


def test_reject_changed_anchor_or_coordinate_verification(
    replay, monkeypatch, tmp_path
):
    run = replay["run"]
    monkeypatch.setitem(run.__globals__, "_measure", lambda *args: {})
    with pytest.raises(ValueError, match="differ for trpr"):
        run(structures=tmp_path)
    monkeypatch.setattr(replay["recall"], "run", lambda: {})
    with pytest.raises(ValueError, match="original 4 Å report changed"):
        run()
