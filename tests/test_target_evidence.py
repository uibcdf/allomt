"""Source identity and scientific comparability are separate evidence gates."""

from dataclasses import asdict, replace

import pytest

import allomt as allo


def context(**changes):
    return replace(
        allo.AllosteryEvidenceContext(
            "target",
            "construct",
            "site",
            "ligand",
            "assay",
            "reference and treated conditions",
            "effect",
            "dimensionless",
        ),
        **changes,
    )


def observation(name, direction="increased", **changes):
    return replace(
        allo.AllosteryObservation(name, context(), direction, name, "table 1"),
        **changes,
    )


def assemble(*rows, sources=None, bibliography=()):
    if sources is None:
        sources = [
            allo.EvidenceSourceReceipt(row.source_id, "retrieved", row.source_id)
            for row in rows
        ]
    return allo.assemble_target_evidence(
        "target", observations=rows, sources=sources, bibliography=bibliography
    )


def test_only_complete_same_context_and_basis_support_opposing_directions():
    result = assemble(observation("one"), observation("two", "decreased"))
    assert result.comparisons[0].opposing_directions
    for changed in (
        context(construct="different"),
        context(conditions=None),
        context(unit="percent"),
    ):
        result = assemble(
            observation("one"), observation("two", "decreased", context=changed)
        )
        assert not any(row.opposing_directions for row in result.comparisons)
    result = assemble(
        observation("one"), observation("two", "decreased", basis="prediction")
    )
    assert len(result.comparisons) == 2
    assert not any(row.opposing_directions for row in result.comparisons)


def test_unknown_fields_never_establish_compatibility_even_when_equal():
    rows = (
        observation("one", context=context(conditions=None)),
        observation("two", "decreased", context=context(conditions=None)),
    )
    result = assemble(*rows)
    assert result.status == "incomplete"
    assert result.comparisons == ()
    assert result.incomplete_context_ids == ("one", "two")


def test_missing_or_mismatched_source_preserves_unverified_claim():
    for sources in (
        [],
        [allo.EvidenceSourceReceipt("one", "retrieved", "other")],
        [allo.EvidenceSourceReceipt("one", "retrieval_failed")],
    ):
        row = observation("one")
        result = assemble(row, sources=sources)
        assert result.observations == (row,)
        assert result.unverified_observation_ids == ("one",)
        assert result.comparisons == ()
        assert result.attribution["references"] == []
    assert assemble().status == "no_curated_observations"


def test_readout_units_and_order_are_required():
    with pytest.raises(ValueError, match="unit"):
        observation("one", context=context(unit=None), interval=(1, 2))
    for interval in ((2, 1), (True, 1), (float("nan"), 1)):
        with pytest.raises(ValueError):
            observation("one", interval=interval)
    with pytest.raises(TypeError, match="ordered"):
        observation("one", interval={1, 2})


def test_duplicate_ids_and_wrong_targets_are_rejected():
    with pytest.raises(ValueError, match="duplicate"):
        assemble(observation("one"), observation("one"))
    with pytest.raises(ValueError, match="requested target"):
        assemble(observation("one", context=context(target="other")))


def test_synthetic_controls_do_not_become_source_verified_experiments():
    result = assemble(observation("control", basis="control"), sources=[])
    assert result.status == "controls_only"
    assert result.control_observation_ids == ("control",)
    assert result.verified_observation_ids == ()
    assert result.attribution["references"] == []


def test_credit_contains_only_verified_sources_and_is_detached():
    sources = [allo.EvidenceSourceReceipt("one", "retrieved", "one")]
    bibliography = [
        dict(id="one", type="dataset", title="Declared data"),
        dict(id="two", type="dataset", title="Unavailable data"),
    ]
    result = assemble(
        observation("one"),
        observation("two"),
        sources=sources,
        bibliography=bibliography,
    )
    assert [row["id"] for row in result.attribution["references"]] == ["one"]
    assert result.attribution["uses"][0]["roles"] == ["data_source"]
    bibliography[0]["title"] = "changed"
    assert result.attribution["references"][0]["title"] == "Declared data"
    assert asdict(result)["observations"][1]["source_id"] == "two"
