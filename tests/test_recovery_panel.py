from dataclasses import replace

import pytest

from allomt import RankingRecovery, SiteRecovery, summarize_recovery_panel

METHODS = ("geometry", "matched")


def _case(geometry, matched):
    return SiteRecovery(
        (),
        (),
        (),
        (),
        tuple(
            RankingRecovery(method, *outcome)
            for method, outcome in zip(METHODS, (geometry, matched), strict=True)
        ),
        3,
        0.5,
        0.0,
    )


def _summarize(cases):
    return summarize_recovery_panel(
        cases, methods=METHODS, baseline="geometry", top_k=3
    )


def test_panel_preserves_rank_availability_and_both_recovery_denominators():
    first = ("recovered", 1)
    fourth = ("rank_miss", 4)
    unranked = ("unranked", None)
    undetected = ("not_detected", None)
    unresolved = ("reference_unresolved", None)
    cases = {
        "improved": _case(fourth, first),
        "tied": _case(first, first),
        "worsened": _case(first, fourth),
        "no_matched_rank": _case(first, unranked),
        "no_baseline_rank": _case(unranked, first),
        "undetected": _case(undetected, undetected),
        "unresolved": _case(unresolved, unresolved),
        "failed": None,
    }
    summary = _summarize(cases)
    geometry, matched = summary.methods
    (comparison,) = summary.paired

    assert summary.cases == tuple(cases)
    assert geometry.recovered == matched.recovered == 3
    assert geometry.available_ranks == matched.available_ranks == 4
    assert geometry.resolved_references == matched.resolved_references == 6
    assert matched.recovery_fraction == 3 / 6
    assert matched.recovery_among_ranked == 3 / 4
    assert matched.cases_by_outcome == {
        "recovered": ("improved", "tied", "no_baseline_rank"),
        "rank_miss": ("worsened",),
        "unranked": ("no_matched_rank",),
        "not_detected": ("undetected",),
        "reference_unresolved": ("unresolved",),
        "failed": ("failed",),
    }
    assert [
        (row.case, row.baseline_rank, row.method_rank) for row in comparison.paired
    ] == [
        ("improved", 4, 1),
        ("tied", 1, 1),
        ("worsened", 1, 4),
    ]
    assert (comparison.better, comparison.tied, comparison.worse) == (1, 1, 1)
    assert comparison.only_method_ranked == ("no_baseline_rank",)
    assert comparison.only_baseline_ranked == ("no_matched_rank",)


def test_panel_preserves_undefined_recovery_when_all_runs_fail():
    summary = _summarize({"failed": None})
    assert all(row.recovery_fraction is None for row in summary.methods)
    assert all(row.recovery_among_ranked is None for row in summary.methods)
    assert all(row.cases_by_outcome["failed"] == ("failed",) for row in summary.methods)
    assert summary.paired[0].paired == ()


def test_panel_rejects_incompatible_recoveries():
    original = _case(("recovered", 1), ("rank_miss", 5))
    with pytest.raises(ValueError, match="same recovery criteria"):
        _summarize({"original": original, "other": replace(original, min_jaccard=0.2)})
    with pytest.raises(ValueError, match="same recovery criteria"):
        _summarize({"other": replace(original, top_k=2)})
    with pytest.raises(ValueError, match="declared methods once"):
        _summarize({"missing": replace(original, rankings=original.rankings[:1])})
