"""Regression checks for the assembly pairs in the #37 protocol."""

import json
from pathlib import Path
from runpy import run_path

import pytest

_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def replay(monkeypatch):
    monkeypatch.syspath_prepend(str(_ROOT / "examples"))
    return run_path(str(_ROOT / "examples/replay_interface_site_recovery.py"))


def test_new_cases_exclude_controls_and_symmetry_copies(replay):
    report = replay["run"]()
    for summary in report["new_cases_only"].values():
        assert summary["cases"] == ("gpb", "glun1_glun2a")
        (geometry,) = summary["methods"]
        assert geometry["resolved_references"] == geometry["available_ranks"] == 2
        assert geometry["cases_by_outcome"]["rank_miss"] == ("gpb",)
        assert geometry["cases_by_outcome"]["recovered"] == ("glun1_glun2a",)
    cases = report["cases"]
    assert cases["glua2"]["family"] == cases["glun1_glun2a"]["family"]
    assert cases["glua2"]["role"] == "previous_homodimer"
    assert cases["glua2"]["every_subunit"]["matched_sites"] == ("POC-1",)


def test_dimer_comparison_retains_per_mapping_ties_and_different_denominators(replay):
    cases = replay["run"]()["cases"]
    gpb = cases["gpb"]
    assert gpb["candidate_count"] == 83
    assert gpb["highest_recall"] == [
        ("as_deposited", "POC-14"),
        ("exchanged_subunits", "POC-15"),
    ]
    assert gpb["every_subunit"]["matched_sites"] == ("POC-14", "POC-15")
    assert gpb["every_subunit"]["rankings"][0]["best_rank"] == 14
    best = max(gpb["positive_overlaps"], key=lambda row: row["jaccard"])
    assert best["candidate_size"] == 20
    assert best["mapped_reference_recall"] == 9 / 18
    assert best["jaccard"] == 9 / 29
    assert best["mapped_recall_by_subunit"] == {"A": 2 / 9, "A-2": 7 / 9}

    nmda = cases["glun1_glun2a"]
    assert nmda["candidate_count"] == 37
    assert nmda["every_subunit"]["eligible_mappings"] == ("as_deposited",)
    assert nmda["every_subunit"]["matched_sites"] == ("POC-1",)
    assert nmda["every_subunit"]["rankings"][0]["best_rank"] == 1
    best = max(nmda["positive_overlaps"], key=lambda row: row["jaccard"])
    assert best["candidate_size"] == 34
    assert best["mapped_reference_recall"] == 12 / 17
    assert best["jaccard"] == 12 / 39
    assert best["mapped_recall_by_subunit"] == {"A": 6 / 10, "B": 6 / 7}


def test_both_bts_definitions_switch_from_a_one_sided_match(replay):
    controls = replay["run"]()["tctim_development"]
    assert len(controls) == 2
    for case in controls.values():
        assert case["whole_site"]["matched_sites"] == ("POC-5",)
        assert case["every_subunit"]["matched_sites"] == ("POC-1",)
        assert case["highest_recall"] == [("as_deposited", "POC-1")]
        assert [
            r["method"]
            for r in case["every_subunit"]["rankings"]
            if r["outcome"] == "recovered"
        ] == ["geometry"]


def test_portable_cohort_matches_its_original_receptor_axes(replay):
    data = replay["_DATA"]
    protocol = json.loads((data / "interface_site_protocol.json").read_bytes())
    snapshots = json.loads((data / "interface_site_candidates.json").read_bytes())
    for case in protocol["cases"]:
        analysis = replay["bts"]._recorded_analysis(snapshots[case["id"]])
        assert analysis.receptor.source_id == case["apo"]["sha256"]
        assert analysis.receptor.structure_index == 0
        assert analysis.ranks["geometry"].keys() == {
            s.site_id for s in analysis.candidates
        }
        for site in analysis.candidates:
            assert set(site.groups) == {
                analysis.receptor.atom_groups[i] for i in site.atoms
            }


def test_changed_coordinate_readback_cannot_replace_the_cohort(
    replay, monkeypatch, tmp_path
):
    run = replay["run"]
    monkeypatch.setitem(run.__globals__, "_rebuild", lambda *args: {})
    with pytest.raises(ValueError, match="changed for gpb"):
        run(structures=tmp_path)
