"""Coverage and live replay of the prespecified DL121 comparison."""

import os
from decimal import Decimal
from pathlib import Path

import pytest

import allomt


@pytest.fixture
def case(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import evaluate_dhfr_communication

    return evaluate_dhfr_communication


def test_comparison_leaves_an_unmeasured_nominee_unresolved(case):
    panel = {
        "cutoff_angstrom": 8,
        "source": 121,
        "paths": [(121, 1, 2, 27), (121, 1, 3, 4, 5, 27)],
        "current_top": [(i, 0.1) for i in (1, 2, 3, 5, 6)],
        "unit_current_top": [1, 2, 3, 5, 6],
        "degree_top": [1, 2, 3, 4, 6],
        "closest_to_both": [1, 2, 3, 5, 6],
        "fewest_total_hops": [1, 2, 3, 5, 6],
    }
    sites = {n: {"median": Decimal("0.005")} for n in (1, 2, 3, 5, 6)}
    (result,) = case.evaluate([panel], sites)
    assert result["scores"]["path_rank"] == {
        "observed": 4,
        "nominees": [1, 2, 3, 4, 5],
        "site_medians": [0.005, 0.005, 0.005, None, 0.005],
        "mean": None,
    }
    assert result["scores"]["weighted_current"]["mean"] == 0.005
    assert result["meets_gain"] is None


def test_live_dhfr_predictions_measurements_and_credit(case):
    root = os.environ.get("ALLOMT_DHFR_DATA")
    if not root:
        pytest.skip("Set ALLOMT_DHFR_DATA to the verified data root")
    ackredit = pytest.importorskip("ackredit")
    enm = pytest.importorskip("elastnetmt")
    root = Path(root)
    structure = root / "structures/1RX2.pdb"
    observations = root / "references/dhfr_dl121/elife-68346-fig3-data1-v2.csv"
    with ackredit.session("screen"), allomt.attribution(), enm.attribution():
        rows, results, provider, _ = case.run(structure)
        case.credit_screen(ackredit, results, provider)
        source_ids = {
            item["id"] for item in ackredit.get_attribution().to_dict()["items"]
        }
    assert case.PAPER not in source_ids and case.DATA not in source_ids
    assert "doi:10.2210/pdb1rx2/pdb" in source_ids
    assert rows[0]["paths"][0] == (121, 14, 7, 27)
    assert rows[0]["current_top"][0] == pytest.approx((24, 0.2673975174))
    assert all(row["current_top_off_leading_path"] for row in rows)

    with ackredit.session("observations"), allomt.attribution(), enm.attribution():
        evaluation = case.study(structure, observations, recorder=ackredit)
        observed_ids = {
            item["id"] for item in ackredit.get_attribution().to_dict()["items"]
        }
    assert observed_ids == source_ids | {case.PAPER, case.DATA}
    assert "doi:10.1021/acs.jctc.8b01197" in source_ids
    assert evaluation["resolved_sites"] == 140
    assert evaluation["variants"]["different_reference_residue"] == 21
    assert sum(evaluation["variants"].values()) == 3339
    primary = evaluation["panels"][0]
    expected = {
        "weighted_current": (5, 0.0043),
        "path_rank": (5, 0.0041),
        "unit_current_top": (5, 0.0044),
        "degree_top": (3, None),
        "closest_to_both": (5, 0.0037),
        "fewest_total_hops": (4, None),
    }
    assert {
        k: (v["observed"], v["mean"]) for k, v in primary["scores"].items()
    } == expected
    assert all(panel["meets_gain"] is None for panel in evaluation["panels"])
