"""Protect the single-family tafamidis sensitivity comparison in AlloMT #40."""

from pathlib import Path
from runpy import run_path

import pytest

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture
def replay(monkeypatch):
    monkeypatch.syspath_prepend(str(_EXAMPLES))
    return run_path(str(_EXAMPLES / "replay_tafamidis_poses.py"))


def test_coordinates_distinguish_repeated_records_from_symmetry_partners(replay):
    protocol = {
        "heavy_atoms": ["X", "Y"],
        "records_by_position": {
            "left": [["C", "A"], ["C-2", "B"]],
            "right": [["C", "B"], ["C-2", "A"]],
        },
        "symmetry_pairs": [["left", "right"]],
        "assembly_operation": {"axis_signs": [-1, -1, 1]},
        "coordinate_tolerance": {"unit": "angstrom", "value": 1e-5},
    }
    left = {"X": (1, 2, 3), "Y": (4, 5, 6)}
    right = {"Y": (-4, -5, 6), "X": (-1, -2, 3)}
    records = {
        ("C", "A"): left,
        ("C-2", "B"): left,
        ("C", "B"): right,
        ("C-2", "A"): right,
    }
    check = replay["_check_positions"]
    check(records, protocol)
    with pytest.raises(ValueError, match="unexpected assembly"):
        check(records | {("C", "B"): left}, protocol)
    with pytest.raises(ValueError, match="unexpected assembly"):
        check(records | {("C-2", "B"): left | {"X": (1, 2, 3.1)}}, protocol)
    with pytest.raises(ValueError, match="incomplete"):
        check(records | {("C", "A"): {"X": (1, 2, 3)}}, protocol)
    with pytest.raises(ValueError, match="angstroms"):
        check(
            records, protocol | {"coordinate_tolerance": {"unit": "nm", "value": 1e-5}}
        )


def test_distinct_positions_keep_one_family_and_the_same_frozen_cohort(replay):
    study = replay["run"]()
    assert study["family"] == "transthyretin"
    assert study["receptor"] == "1F41" and study["candidate_count"] == 30
    assert set(study["positions"]) == {"C_A", "C_B", "D_A", "D_B"}
    records = [tuple(r) for pair in study["records_by_position"].values() for r in pair]
    assert len(set(records)) == len(records) == 8
    assert [s["persists"] for s in study["by_distance"]] == [False, True, False]
    for pair in study["symmetry_checks"]:
        assert all(
            c["same_contacts_after_exchange"] and c["same_decisions"]
            for c in pair["checks"]
        )
    for rows in study["positions"].values():
        assert [row["distance"] for row in rows] == [3.5, 4, 4.5]
        assert [[r["best_rank"] for r in row["rules"]] for row in rows] == [
            [3, 3, 3, 3, 3],
            [3, 3, 3, 4, None],
            [4, 4, 4, 4, None],
        ]
        for row in rows:
            assert row["candidate_count"] == 30
            assert len(row["eligible_mappings"]) == 4
            assert all(
                not change["pockets_changed"] and not change["outcome_changed"]
                for change in row["versus_anchor_pose"]
            )
            for rule in row["rules"]:
                assert len(rule["winning_pairs"]) == 2 * len(rule["matched_sites"])


def test_environment_changes_contact_counts_and_score_gap(replay):
    poses = replay["run"]()["positions"]
    for pose, sizes in (("C_A", [4, 13, 19]), ("D_A", [4, 15, 17])):
        assert [len(row["reference_groups"]) for row in poses[pose]] == sizes
    for name, scores, count in (
        ("C_A", (10 / 15, 11 / 24), 4),
        ("D_A", (10 / 17, 13 / 24), 6),
    ):
        row = poses[name][1]
        assert row["rules"][1]["qualifying_pockets"] == count
        for site, score in zip(("POC-3", "POC-4"), scores, strict=True):
            hits = [h for h in row["positive_overlaps"] if h["site_id"] == site]
            assert {h["jaccard"] for h in hits} == {score}
            if site == "POC-4":
                assert all(
                    [g[1] for g in h["missed_mapped_groups"]] == ["118", "118"]
                    for h in hits
                )
    hit = next(
        h for h in poses["D_A"][1]["positive_overlaps"] if h["site_id"] == "POC-3"
    )
    assert sorted(int(g[1]) for g in hit["missed_mapped_groups"]) == [
        15,
        15,
        106,
        118,
        118,
    ]


def test_switch_requires_every_position_to_resolve_and_change_rank(replay):
    protocol = {
        "switch": {"baseline": 0, "stricter": 0.75, "ranks": [3, 4]},
        "contact_distances": {"values": [4]},
    }
    row = {
        "eligible_mappings": ("direct",),
        "rules": [
            {"min_subunit_recall": 0, "best_rank": 3},
            {"min_subunit_recall": 0.75, "best_rank": 4},
        ],
    }
    rows = {"one": [row], "two": [row | {"eligible_mappings": ()}]}
    result = replay["_switch"](rows, 0, protocol)
    assert not result["persists"] and result["unresolved"] == ["two"]


def test_anchor_and_coordinate_drift_stop_the_replay(replay, monkeypatch, tmp_path):
    run = replay["run"]
    monkeypatch.setitem(run.__globals__, "_measure", lambda *args: {})
    with pytest.raises(ValueError, match="receptor groups changed"):
        run(structures=tmp_path)
    monkeypatch.setattr(replay["distance"], "run", lambda: {})
    with pytest.raises(ValueError, match="distance report changed"):
        run()
