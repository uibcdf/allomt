"""Keep the paired comparisons and independent families in #38 reproducible."""

import json
from pathlib import Path
from runpy import run_path

import pytest

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture
def replay(monkeypatch):
    monkeypatch.syspath_prepend(str(_EXAMPLES))
    return run_path(str(_EXAMPLES / "replay_subunit_recall.py"))


def test_recall_sweep_keeps_four_families_and_all_misses_in_the_denominator(replay):
    report = replay["run"]()
    cases = report["cases"]
    assert tuple(cases) == ("trpr", "cap", "hb", "ttr")
    assert len({case["family"] for case in cases.values()}) == 4
    summaries = report["new_cases_only"]
    assert [row["min_subunit_recall"] for row in summaries] == [0, 0.25, 0.5, 0.75, 1]
    for row, successes in zip(summaries, (3, 3, 3, 2, 1), strict=True):
        assert row["summary"]["cases"] == tuple(cases)
        (geometry,) = row["summary"]["methods"]
        assert geometry["resolved_references"] == 4
        assert geometry["recovery_fraction"] == successes / 4
        assert "hb" in geometry["cases_by_outcome"]["not_detected"]
    changes = [row["versus_one_hit"] for row in summaries[1:]]
    assert not any(row["meets_follow_up_rule"] for row in changes)
    assert not any(row["improved_weakest_side"] for row in changes[:2])
    assert (
        changes[2]["changed_winners"] == changes[2]["improved_weakest_side"] == ["ttr"]
    )
    assert changes[2]["lost_matches"] == []
    assert changes[2]["lost_top_three"] == ["ttr"]
    assert changes[3]["lost_matches"] == ["cap", "ttr"]


def test_tetramers_require_only_the_contacting_pair_and_count_tied_maps_once(replay):
    cases = replay["run"]()["cases"]
    hb = cases["hb"]
    assert hb["required_subunits"]["direct"] == {"B": (142, 222), "D": (429, 509)}
    assert {row["site_id"] for row in hb["positive_overlaps"]} == {
        "POC-20",
        "POC-33",
        "POC-43",
    }
    assert hb["best_attainable_minimum"] == 0
    assert all(row["outcome"] == "not_detected" for row in hb["rules"])

    ttr = cases["ttr"]
    assert ttr["mapped_counts"]["direct"] == {"A": 6, "A-2": 7}
    assert [row["qualifying_pockets"] for row in ttr["rules"]] == [6, 4, 2, 1, 0]
    loose, strict = ttr["rules"][0], ttr["rules"][3]
    assert loose["weakest_winning_side"] == 5 / 7
    assert loose["matched_sites"] == ("POC-3",)
    assert strict["weakest_winning_side"] == ttr["best_attainable_minimum"] == 5 / 6
    assert strict["winning_pairs"] == [
        ("direct", "POC-4"),
        ("exchange_copies", "POC-4"),
    ]
    assert strict["matched_sites"] == ("POC-4",)
    assert strict["outcome"] == "rank_miss" and strict["best_rank"] == 4


def test_asymmetric_denominators_and_prior_controls(replay):
    report = replay["run"]()
    cap = report["cases"]["cap"]
    assert cap["mapped_counts"]["exchanged"] == {"A": 15, "B": 2}
    assert cap["best_attainable_minimum"] == 14 / 15
    assert cap["rules"][-1]["outcome"] == "not_detected"
    assert report["cases"]["trpr"]["rules"][-1]["outcome"] == "recovered"
    controls = report["controls"]
    assert len(controls) == 5
    gpb = controls["gpb"]
    assert gpb["best_attainable_minimum"] == 1 / 3
    assert [row["best_rank"] for row in gpb["rules"]] == [14, 25, None, None, None]
    assert gpb["rules"][1]["matched_sites"] == ("POC-25",)
    assert controls["glun1_glun2a"]["best_attainable_minimum"] == 0.6
    for name in ("glua2", "ROAD 1SUX_B401BTS", "Q-BioLiP BL554375"):
        assert controls[name]["rules"][-1]["matched_sites"] == ("POC-1",)


def test_all_pockets_preserve_original_atom_and_group_axes(replay):
    directory = replay["_DATA"]
    protocol = json.loads((directory / "subunit_recall_protocol.json").read_bytes())
    records = json.loads((directory / "subunit_recall_candidates.json").read_bytes())
    panel = replay["panel"]
    for case, data in panel._cases(protocol, records):
        analysis = panel.bts._recorded_analysis(data)
        assert analysis.receptor.source_id == case["apo"]["sha256"]
        assert set(analysis.ranks["geometry"]) == {
            s.site_id for s in analysis.candidates
        }
        for site in analysis.candidates:
            assert set(site.groups) == {
                analysis.receptor.atom_groups[i] for i in site.atoms
            }
        for label, mapping in case["chain_maps"].items():
            assert set(mapping.values()) == set(analysis.receptor.assembly.split("+"))
            assert all(
                info["mapped_ca"] > 0 for info in data["correspondence"][label].values()
            )


def test_structural_verification_refuses_changed_candidates(
    replay, monkeypatch, tmp_path
):
    monkeypatch.setattr(replay["panel"], "_rebuild", lambda *args: {})
    with pytest.raises(ValueError, match="changed for trpr"):
        replay["run"](structures=tmp_path)
