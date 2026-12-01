from copy import deepcopy
from dataclasses import replace

import pytest

from allomt import (
    ReceptorContext,
    SiteScore,
    SpectralSiteEvidence,
    SpectralSiteScore,
    prioritize_apop_size_adjusted,
)

_APOP = "apop_mechanical_shift"


@pytest.fixture
def evidence():
    receptor = ReceptorContext("analytical", "A", (0, 0, *range(1, 21)))
    sites = {
        "target": (1, 2, 3),
        "peer_a": (4, 5, 6),
        "peer_b": (7, 8),
        "peer_c": (9, 10),
        "overlap": (0, 11),
        "large": (12, 13, 14, 15, 16),
        "single": (17,),
        "unknown": (19, 20),
    }
    values = (12, 2, 4, 6, 100, 60, 0, None)
    measured = {
        label: SpectralSiteScore(
            SiteScore("mean mode shift", value, "percent", "APOP mechanical", "test"),
            (18,) if value is None else (),
        )
        for label, value in zip(sites, values, strict=True)
    }
    return SpectralSiteEvidence(
        receptor,
        sites,
        {_APOP: measured},
        {},
        {
            _APOP: {
                "attribution": {"operation": "apop"},
                "metadata": {
                    "source_frame": 0,
                    "node_map": {
                        "atom_index": [0, *range(2, 22)],
                        "group_index": list(range(21)),
                    },
                },
            }
        },
    )


def test_apop_adjustment_counts_pairs_and_matches_disjoint_groups(evidence):
    result = prioritize_apop_size_adjusted(evidence)
    rows = {row.site_id: row for row in result.sites}
    target = rows["target"]
    assert target.group_count == 3
    assert target.modeled_pair_count == 3
    assert target.shift_per_pair == 4
    assert target.control_sites == ("peer_a", "peer_b", "peer_c")
    assert target.control_median == 4
    assert target.matched_excess == 8
    assert result.ranks["apop_size_matched_excess"]["target"] == 2
    assert result.shift_per_pair_unit == "percent per modeled node pair"


def test_pair_scores_survive_insufficient_peers_and_missing_evidence_is_explicit(
    evidence,
):
    result = prioritize_apop_size_adjusted(evidence)
    rows = {row.site_id: row for row in result.sites}
    assert rows["large"].modeled_pair_count == 10
    assert rows["large"].shift_per_pair == 6
    assert rows["large"].control_status == "insufficient_controls"
    assert rows["single"].modeled_pair_count == 0
    assert rows["single"].control_status == "fewer_than_two_groups"
    assert rows["unknown"].modeled_pair_count is None
    assert rows["unknown"].control_status == "unavailable_shift"
    assert result.ranks["apop_size_matched_excess"]["large"] is None
    assert all(
        result.ranks["apop_shift_per_pair"][site] is None
        for site in ("single", "unknown")
    )


def test_apop_adjustment_rejects_ambiguous_node_counts_and_other_score_units(evidence):
    scans = deepcopy(evidence.scans)
    node_map = scans[_APOP]["metadata"]["node_map"]
    node_map["atom_index"].append(1)
    node_map["group_index"].append(0)
    with pytest.raises(ValueError, match="one modeled node per group"):
        prioritize_apop_size_adjusted(replace(evidence, scans=scans))

    measurements = deepcopy(evidence.measurements)
    original = measurements[_APOP]["target"]
    measurements[_APOP]["target"] = replace(
        original, score=replace(original.score, unit="z")
    )
    with pytest.raises(ValueError, match="mechanical shifts in percent"):
        prioritize_apop_size_adjusted(replace(evidence, measurements=measurements))
