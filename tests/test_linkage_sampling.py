"""Known-truth controls for bias caused by an unvisited state."""

from pathlib import Path

import pytest

import allomt


@pytest.fixture
def example(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import check_linkage_sampling

    return check_linkage_sampling


def test_unvisited_state_can_reverse_linkage_despite_replicate_agreement(example):
    results = example.run()
    assert results["equilibrium_ratio"] == pytest.approx(4288 / 2209)
    for comparison in results["comparisons"]:
        draw, confined = comparison["independent"], comparison["confined"]
        n = draw["draws"]
        assert confined["pooled_ratio"] == confined["per_run_ratio"] == 16 / 25
        assert confined["unassigned"] == 0
        assert confined["unvisited"] == ["C"]
        assert draw["possible_count_vectors"] == (n + 1) * (n + 2) // 2
        # Only a mixture of A and B without C gives negative linkage at these sizes.
        assert draw["negative_linkage"] == pytest.approx(
            (3 / 4) ** n - 2 * (3 / 8) ** n, rel=1e-14, abs=0
        )
        assert draw["neutral_linkage"] == pytest.approx(
            (1 / 4) ** n + 2 * (3 / 8) ** n, rel=1e-14, abs=0
        )
        assert draw["missing_c"] == (3 / 4) ** n
        assert draw["missing_any_state"] == pytest.approx(
            2 * (5 / 8) ** n + (3 / 4) ** n - draw["neutral_linkage"],
            rel=1e-14,
            abs=0,
        )
        lo, median, hi = draw["forecast_quantiles_025_500_975"]
        assert 1 < lo < median < hi


def test_unassigned_observation_is_not_discounted(example):
    with pytest.raises(ValueError, match="unassigned"):
        example.forecast((2, 2, 0), unassigned=1)


def test_sampling_forecasts_keep_only_the_executed_reweighting_credit(example):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("linkage sampling"), allomt.attribution():
        forecasts = [example.forecast(counts) for counts in ((3, 3, 2), (2, 2, 0))]
        combined = ackredit.get_attribution().to_dict()["items"]
    ids = {"doi:10.1073/pnas.1120519109"}
    assert {item["id"] for item in combined} == ids
    for result in forecasts:
        assert result.attribution["status"] == "recorded"
        assert {item["id"] for item in result.attribution["ackredit"]["items"]} == ids
        assert result.attribution["uses"][0]["roles"] == ["scientific_criterion"]
