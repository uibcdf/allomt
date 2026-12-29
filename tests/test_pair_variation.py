"""Analytical contrasts in devguide/pdz2_contrast.md."""

import pytest

import allomt

REF = allomt.ReceptorContext("synthetic", "CA", (0, 1, 2))
PAIR = (0, 1)
METHODS = {"doi:10.1016/j.neuroimage.2015.12.012", "doi:10.51628/001c.27664"}


def samples(*values):
    return [
        allomt.PairMapSample([label], {PAIR: x})
        for label, x in zip("abcd", values, strict=True)
    ]


def score(maps, observable="signed", **kwargs):
    return allomt.compare_pair_variation(
        maps[:2],
        maps[2:],
        observable=observable,
        **{"reference": REF, "provenance": "test", **kwargs},
    )


def test_opposite_signs_and_constant_binary_maps():
    maps = samples(0.5, 0.5, -0.5, -0.5)
    signed = score(maps)
    assert signed.n_pairs == 1 and signed.within == 0
    assert signed.direct == signed.swapped == signed.between == signed.excess == 1
    magnitude = score(maps, "magnitude")
    assert magnitude.excess == magnitude.between == 0
    assert magnitude.after[0].values[PAIR] == -0.5
    joined = score(samples(False, False, True, True), "coassignment")
    assert joined.excess == 1
    fixed = score(samples(*([True] * 4)), "coassignment")
    assert fixed.excess == fixed.between == fixed.within == 0


def test_pairing_can_change_the_product_and_negative_excess_is_retained():
    maps = samples(False, True, False, True)
    result = score(maps, "coassignment")
    assert result.within_before == result.within_after == 1
    assert result.between == 0.5
    assert result.direct == 0 and result.swapped == -1
    assert result.excess == -0.5
    other = score(maps[:2] + maps[:1:-1], "coassignment")
    assert other.swapped == result.direct and other.direct == result.swapped
    assert other.excess == result.excess


def test_align_unordered_pairs_retain_runs_and_detach_inputs():
    maps = samples(0, 1, 0.5, 0.5)
    for s in maps:
        s.values[2, 1] = 0.0
    maps[3].values.clear()
    maps[3].values.update({(1, 2): 0, (1, 0): 0.5})
    result = score(maps)
    maps[3].values.clear()
    maps[3].runs.append("more")
    assert result.n_pairs == 2 and result.after[1].values == {PAIR: 0.5, (1, 2): 0}
    assert result.after[1].runs == ("d",)
    assert result.within_before == 0.5 and result.within_after == 0
    assert result.between == 0.125 and result.within == 0.25
    assert result.excess == result.between - result.within == -0.125


@pytest.mark.parametrize("runs", [[], [" "], ["a"], ["c", "d"], "c", {1}])
def test_reject_empty_unbalanced_or_reused_run_ids(runs):
    maps = samples(0, 1, 0, 1)
    maps[2] = allomt.PairMapSample(runs, {PAIR: 0})
    with pytest.raises((ValueError, TypeError)):
        score(maps)


@pytest.mark.parametrize(
    "values",
    [
        {},
        {(0, 0): 0},
        {(0, 3): 1},
        {(1,): 1},
        {(0, 1, 2): 1},
        {(0, 2): 1},
        {PAIR: 0, (1, 0): 0},
        {PAIR: float("nan")},
        {PAIR: -1.01},
        {PAIR: True},
        {PAIR: None},
        {PAIR: 0, (1, 2): 1},
    ],
)
def test_reject_partial_duplicate_or_invalid_observations(values):
    maps = samples(0, 1, 0, 1)
    maps[2] = allomt.PairMapSample(["c"], values)
    with pytest.raises((ValueError, TypeError)):
        score(maps)


def test_require_complete_explained_comparison():
    maps = samples(0, 1, 0, 1)
    with pytest.raises(ValueError, match="two samples"):
        score(maps[:-1])
    with pytest.raises(TypeError, match="boolean"):
        score(maps, "coassignment")
    with pytest.raises(ValueError, match="observable"):
        score(maps, "unknown")
    with pytest.raises(ValueError, match="provenance"):
        score(maps, provenance="")
    with pytest.raises(TypeError, match="ReceptorContext"):
        score(maps, reference="fake")


def test_method_credit_is_local_and_earned_only_on_success():
    ackredit = pytest.importorskip("ackredit")
    maps = samples(0.5, 0, 0.25, 0)
    offline = score(maps)
    assert offline.attribution["status"] == "offline"
    assert {r["id"] for r in offline.attribution["references"]} == METHODS
    with ackredit.session("variation"), allomt.attribution():
        with pytest.raises(ValueError):
            score(maps[:-1])
        assert not ackredit.get_attribution().report("bibtex").strip()
        for observable in ("signed", "magnitude"):
            result = score(maps, observable)
            assert result.attribution["status"] == "recorded"
            assert {u["item_id"] for u in result.attribution["uses"]} == METHODS
            assert all(
                u["roles"] == ["scientific_criterion"]
                for u in result.attribution["uses"]
            )
        bib = ackredit.get_attribution().report("bibtex")
    assert bib.count("@") == 2
    assert all(key.removeprefix("doi:") in bib for key in METHODS)
