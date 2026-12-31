"""Case guards for the five AlloMT follow-up milestones."""

import os
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(autouse=True)
def examples(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "examples"))


@pytest.fixture
def shared():
    path = os.getenv("ALLOMT_MILESTONE_DATA")
    if path is None:
        pytest.skip("Set ALLOMT_MILESTONE_DATA to the pinned shared inputs")
    return Path(path)


def test_pklr_masks_do_not_outperform_the_structural_controls(shared):
    import evaluate_pklr_interventions as case

    pytest.importorskip("elastnetmt")
    workbook = shared / "references/pyk_substitutionome/PYK-SubstitutionOME-v4.xlsx"
    result, _, _ = case.run(shared / "structures/4IMA.pdb", workbook)
    assert result["anchors"] == [("A", 526), ("A", 307)]
    assert result["assay_coverage"] == {
        "inactive_or_unmeasurable_basal": 49,
        "quantified": 363,
        "missing_or_unquantified": 15,
    }
    assert result["result"]["common"] == 287
    assert result["result"]["means"]["mask"] == pytest.approx(0.7254363882)
    assert result["result"]["means"]["unit_current"] == pytest.approx(0.8380591201)
    assert result["result"]["nonzero_mask_scores"] == 7
    assert result["result"]["mask_tie_at_cut"]
    assert not result["result"]["passes_gain"]


def test_receive_distinguishes_declared_zero_visits_and_unassigned_mass():
    from check_landscape_linkage_handoff import receive

    unvisited = receive(dict(A=0.5, B=0.5, C=0), dict(A=4, B=4, C=0), 0)
    assert unvisited["status"] == "conditional_on_observed_support"
    assert unvisited["point"] == 0.64
    assert unvisited["unvisited"] == ["C"]
    assert unvisited["declared_sensitivity"]["direction"] == "unresolved"
    unassigned = receive(dict(A=0.375, B=0.375, C=0.125), dict(A=3, B=3, C=1), 0.125)
    assert unassigned["status"] == "unassigned_mass"
    assert unassigned["unvisited"] == []
    assert unassigned["point"] is None
    complete = receive(dict(A=0.375, B=0.375, C=0.25), dict(A=3, B=3, C=2), 0)
    assert complete["point"] == pytest.approx(4288 / 2209)


def test_hsp90_models_predict_heldout_videos_at_two_lags(shared):
    import compare_hsp90_videos as case

    path = shared / "references/hsp90_aha1/elife-57180-fig2-data1-v1.zip"
    result, models = case.run(path)
    p0, k0 = result["training_fit"]["reference"]
    p1, k1 = result["training_fit"]["treated"]
    assert p1 - p0 == pytest.approx(0.1823549758)
    assert k1 - k0 == pytest.approx(0.0038962080)
    assert models["both"].pattern == "unresolved"
    for comparisons in result["heldout"].values():
        ratings = comparisons["models"]
        assert set(ratings["population"]["by_video"]) == {0, 2, 4, 6}
        assert ratings["population"]["mean_brier"] < ratings["unchanged"]["mean_brier"]
        assert ratings["population"]["mean_brier"] < ratings["exchange"]["mean_brier"]
        assert ratings["both"]["mean_brier"] < ratings["exchange"]["mean_brier"]
    one, four = (result["heldout"][lag]["models"] for lag in (1, 4))
    assert one["exchange"]["mean_brier"] == pytest.approx(
        one["unchanged"]["mean_brier"], abs=2e-7
    )
    assert four["exchange"]["mean_brier"] > four["unchanged"]["mean_brier"]


def test_sabueso_archived_http_miss_does_not_change_curated_observations(shared):
    pytest.importorskip("sabueso")
    import replay_sabueso_allostery_evidence as case

    path = shared / "references/sabueso_allostery/europepmc.sqlite"
    result = case.study(path)
    acquisitions = result["acquisitions"]
    assert acquisitions[case.UNRETURNED] == {"status": "source_returned_no_record"}
    for doi in (case.HSP90, case.PKLR):
        record = acquisitions[doi]["source_record"]
        assert record["record"]["total_count"] == 1
        (access,) = record["acquisition_trace"]["records"]
        assert access["access"] == "replay" and access["network_attempts"] == 0
    assert [g["opposing_directions"] for g in result["observations"]] == [
        False,
        False,
        True,
    ]
    assert len(result["observations"][-1]["assertions"]) == 2


def test_family_holdout_selection_and_related_family_sensitivity():
    from compare_family_holdouts import run

    report = run()
    primary = report["primary"]
    methods = primary["fixed"]
    assert primary["families"] == 6
    assert methods["geometry"]["family_mean_top_three"] == 2 / 6
    assert methods["functional_prs"]["family_mean_top_three"] == 1 / 6
    assert methods["control_contrast"]["family_mean_top_three"] == 1 / 6
    assert sum(f["top_three"] for f in primary["leave_one_family_out"]) == 0
    assert report["related_family_sensitivity"]["families"] == 7
