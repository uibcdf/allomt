"""Guard the distinction between whole-site recovery and interface recovery."""

from dataclasses import asdict

import pytest

from allomt import (
    CandidateOverlap,
    InterfaceOverlap,
    InterfaceSiteRecovery,
    ReceptorContext,
    ReferenceMapping,
    SiteRecovery,
    analyze_candidate_sites,
    evaluate_site_recovery,
    summarize_recovery_panel,
)


def _analysis(sites=None):
    sites = {"small": (0, 1), "wide": (0, 2, 3, 4, 5, 6)} if sites is None else sites
    return analyze_candidate_sites(
        {},
        receptor=ReceptorContext("control", "A+B", tuple(range(10))),
        sites=sites,
        geometry_scores={key: -i for i, key in enumerate(sites)},
        functional_atoms=(8,),
        control_regions={"control": (9,)},
    )


_REF = ReferenceMapping("original", "structural control", 3, (0, 1, 2))
_PARTS = {"original": {"A": (0, 1), "B": (2,)}}


def test_filter_precedes_maximum_and_retains_rejected_overlaps():
    analysis = _analysis()
    old = evaluate_site_recovery(analysis, [_REF], top_k=1)
    assert type(old) is SiteRecovery
    assert type(old.overlaps[0]) is CandidateOverlap
    assert "required_subunits" not in asdict(old)
    assert old.matched_sites == ("small",)
    assert old.rankings[0].outcome == "recovered"

    result = evaluate_site_recovery(
        analysis,
        [_REF],
        top_k=1,
        required_subunits=_PARTS,
        additional_rankings={"other": {"small": None, "wide": 1}},
    )
    assert isinstance(result, InterfaceSiteRecovery)
    assert old.attribution == result.attribution
    assert old.attribution["references"][0]["doi"] == "10.5169/seals-266450"
    small, wide = result.overlaps
    assert isinstance(small, InterfaceOverlap)
    assert (small.candidate_size, wide.candidate_size) == (2, 6)
    assert small.jaccard == 2 / 3
    assert wide.jaccard == 2 / 7
    assert small.mapped_reference_recall == wide.mapped_reference_recall == 2 / 3
    assert not small.covers_all_subunits and wide.covers_all_subunits
    assert small.mapped_recall_by_subunit == {"A": 1, "B": 0}
    assert wide.mapped_recall_by_subunit == {"A": 0.5, "B": 1}
    assert result.matched_sites == ("wide",)
    assert [(row.method, row.outcome, row.best_rank) for row in result.rankings] == [
        ("geometry", "rank_miss", 2),
        ("functional_prs", "unranked", None),
        ("control_contrast", "unranked", None),
        ("other", "recovered", 1),
    ]
    above = evaluate_site_recovery(
        analysis, [_REF], min_jaccard=0.3, required_subunits=_PARTS
    )
    assert above.matched_sites == ()
    assert above.rankings[0].outcome == "not_detected"


def test_incomplete_mapping_uses_separate_coverage_and_recall_denominators():
    partial = ReferenceMapping("partial", "control", 4, (0, 1, 2))
    positions = {"partial": {"A": [0, 1], "B": [2, None]}}
    result = evaluate_site_recovery(
        _analysis({"hit": (0, 2)}), [partial], required_subunits=positions
    )
    positions["partial"]["B"].clear()
    assert result.required_subunits["partial"]["B"] == (2, None)
    assert result.coverage_by_subunit == {"partial": {"A": 1, "B": 0.5}}
    assert result.references[0].coverage == 0.75
    assert result.overlaps[0].mapped_reference_recall == 2 / 3
    assert result.overlaps[0].mapped_recall_by_subunit == {"A": 0.5, "B": 1}
    stricter = evaluate_site_recovery(
        _analysis(),
        [partial],
        required_subunits=result.required_subunits,
        min_reference_coverage=0.75,
    )
    assert stricter.rankings[0].outcome == "reference_unresolved"
    assert stricter.eligible_mappings == stricter.overlaps == ()


def test_absent_chain_is_unresolved_even_at_zero_threshold():
    ref = ReferenceMapping("partial", "control", 3, (0, 1))
    parts = {"partial": {"A": (0, 1), "B": (None,)}}
    result = evaluate_site_recovery(
        _analysis(), [ref], min_reference_coverage=0, required_subunits=parts
    )
    assert result.coverage_by_subunit["partial"]["B"] == 0
    assert result.eligible_mappings == ()
    assert result.rankings[0].outcome == "reference_unresolved"
    assert evaluate_site_recovery(_analysis(), [ref]).rankings[0].outcome == "recovered"


@pytest.mark.parametrize("sites", [{}, {"left": (0, 5), "right": (2, 3)}])
def test_distinct_candidates_and_correspondences_never_combine_sides(sites):
    alternate = ReferenceMapping("alternate", "control", 3, (3, 4, 5))
    result = evaluate_site_recovery(
        _analysis(sites),
        [_REF, alternate],
        required_subunits={**_PARTS, "alternate": {"A": (3, 4), "B": (5,)}},
    )
    assert result.eligible_mappings == ("original", "alternate")
    assert result.matched_sites == ()
    assert result.rankings[0].outcome == "not_detected"


def test_multiple_subunits_ties_and_an_unresolved_alternative():
    incomplete = ReferenceMapping("incomplete", "control", 3, (3, 4))
    result = evaluate_site_recovery(
        _analysis({"partial": (0, 1), "first": (0, 1, 2, 4), "second": (0, 1, 2, 5)}),
        [incomplete, _REF],
        required_subunits={
            "incomplete": {"A": [3], "B": [4], "C": [None]},
            "original": {"A": [0], "B": [1], "C": [2]},
        },
        min_jaccard=0.75,
    )
    assert result.eligible_mappings == ("original",)
    assert result.matched_sites == ("first", "second")
    assert result.rankings[0].best_rank == 2


@pytest.mark.parametrize(
    "bad",
    [
        {},
        {"other": _PARTS["original"]},
        {**_PARTS, "other": {}},
        {"original": {"A": (0, 1, 2)}},
        {"original": {"": (0, 1), "B": (2,)}},
        {"original": {"A": (0, 1, 2), "B": ()}},
        {"original": {"A": (0, 1), "B": (1,)}},
        {"original": {"A": (0, 1), "B": (3,)}},
        {"original": {"A": (0, 1), "B": (2, None)}},
        {"original": {"A": (0, 1), "B": (None,)}},
        {"original": {"A": (False, 1), "B": (2,)}},
        {"original": {"A": (0, 1), "B": "2"}},
    ],
)
def test_require_a_complete_disjoint_partition_per_mapping(bad):
    with pytest.raises(ValueError, match="subunit"):
        evaluate_site_recovery(_analysis(), [_REF], required_subunits=bad)


def test_panel_keeps_failures_and_cannot_mix_interface_and_whole_site_rules():
    analysis = _analysis()
    direct = evaluate_site_recovery(analysis, [_REF])
    strict = evaluate_site_recovery(analysis, [_REF], required_subunits=_PARTS)
    empty = evaluate_site_recovery(analysis, [], required_subunits={})
    options = dict(methods=tuple(analysis.ranks), baseline="geometry", top_k=3)
    result = summarize_recovery_panel(
        {"hit": strict, "empty": empty, "failed": None}, **options
    )
    assert result.methods[0].resolved_references == 1
    assert result.methods[0].cases_by_outcome["failed"] == ("failed",)
    assert result.methods[0].cases_by_outcome["reference_unresolved"] == ("empty",)
    with pytest.raises(ValueError, match="same recovery criteria"):
        summarize_recovery_panel({"direct": direct, "strict": strict}, **options)


def test_recall_floor_filters_before_maximizing_jaccard_and_preserves_ties():
    analysis = _analysis(
        {"uneven": (0, 1, 2, 3), "first": (0, 1, 3, 4, 6), "second": (0, 2, 4, 5, 7)}
    )
    reference = ReferenceMapping("pair", "control", 6, tuple(range(6)))
    parts = {"pair": {"A": (0, 1, 2), "B": (3, 4, 5)}}

    def score(**options):
        return evaluate_site_recovery(
            analysis, [reference], required_subunits=parts, top_k=1, **options
        )

    baseline = score()
    assert score(min_subunit_recall=0) == baseline
    assert baseline.matched_sites == ("uneven",)
    assert score(min_subunit_recall=1 / 3).matched_sites == ("uneven",)
    result = score(min_subunit_recall=2 / 3)
    uneven, first, second = result.overlaps
    assert uneven.covers_all_subunits
    assert uneven.weakest_subunit_recall == 1 / 3
    assert uneven.jaccard > first.jaccard == second.jaccard
    assert result.qualifying_overlaps == (first, second)
    assert result.matched_sites == ("first", "second")
    assert result.rankings[0].outcome == "rank_miss"
    assert result.rankings[0].best_rank == 2
    assert not score(min_subunit_recall=2 / 3, min_jaccard=0.6).qualifying_overlaps
    miss = score(min_subunit_recall=0.75)
    assert miss.eligible_mappings == ("pair",)
    assert miss.overlaps == result.overlaps
    assert miss.rankings[0].outcome == "not_detected"


def test_full_recall_uses_mapped_positions_after_the_coverage_check():
    ref = ReferenceMapping("partial", "control", 5, (0, 1, 2, 3))
    parts = {"partial": {"A": [0, 1], "B": [2, None], "C": [3]}}
    analysis = _analysis({"single": (0, 1, 2), "complete": (0, 1, 2, 3)})
    options = dict(required_subunits=parts, min_subunit_recall=1)
    result = evaluate_site_recovery(analysis, [ref], **options)
    assert result.matched_sites == ("complete",)
    assert result.coverage_by_subunit["partial"]["B"] == 0.5
    assert result.qualifying_overlaps[0].weakest_subunit_recall == 1.0
    unresolved = evaluate_site_recovery(
        analysis, [ref], min_reference_coverage=0.6, **options
    )
    assert unresolved.rankings[0].outcome == "reference_unresolved"
    assert not unresolved.qualifying_overlaps


def test_hits_cannot_satisfy_a_recall_floor_across_equivalent_mappings():
    refs = [
        ReferenceMapping(name, "control", 4, (0, 1, 2, 3)) for name in ("one", "two")
    ]
    parts = {
        "one": {"A": (0, 1), "B": (2, 3)},
        "two": {"A": (2, 3), "B": (0, 1)},
    }
    analysis = _analysis({"pocket": (0, 1, 2)})
    result = evaluate_site_recovery(
        analysis, refs, required_subunits=parts, min_subunit_recall=0.75
    )
    assert [r.mapped_reference_recall for r in result.overlaps] == [0.75, 0.75]
    assert [r.weakest_subunit_recall for r in result.overlaps] == [0.5, 0.5]
    assert result.matched_sites == ()
    looser = evaluate_site_recovery(
        analysis, refs, required_subunits=parts, min_subunit_recall=0.5
    )
    assert len(looser.qualifying_overlaps) == 2
    assert looser.matched_sites == ("pocket",)
    with pytest.raises(ValueError, match="same recovery criteria"):
        summarize_recovery_panel(
            {"a": result, "b": looser},
            methods=tuple(analysis.ranks),
            baseline="geometry",
            top_k=3,
        )


@pytest.mark.parametrize(
    "bad", [-0.01, 1.01, float("nan"), float("inf"), True, False, "0.5", None]
)
def test_reject_invalid_recall_floor(bad):
    with pytest.raises(ValueError, match="min_subunit_recall"):
        evaluate_site_recovery(
            _analysis(), [_REF], required_subunits=_PARTS, min_subunit_recall=bad
        )


def test_positive_recall_floor_requires_an_interface():
    with pytest.raises(ValueError, match="required_subunits"):
        evaluate_site_recovery(_analysis(), [_REF], min_subunit_recall=0.1)
