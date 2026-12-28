from statistics import fmean
from types import SimpleNamespace

import pytest

from allomt import ReceptorContext, assess_spectral_site_evidence, combine_site_ranks


@pytest.fixture
def scans():
    receptor = ReceptorContext("analytic receptor", "A", (0, 1, 1, 2, 3))
    metadata = {
        "source_frame": 0,
        "node_map": {"atom_index": [0, 1, 3, 4], "group_index": [0, 1, 2, 3]},
    }
    residue_shifts = {0: 1.0, 1: 5.0, 2: 2.0}

    def aggregate_essa(pockets):
        summary = {}
        for label, members in pockets.items():
            scored = [group for group in members if group in residue_shifts]
            summary[label] = {
                "mean_shift_percent": fmean(residue_shifts[group] for group in scored)
                if scored
                else None,
                "scored_group_indices": scored,
            }
        return summary

    essa = SimpleNamespace(
        attribution={"operation": "essa"},
        metadata=metadata,
        parameters={"reference_modes": 10},
        targets=tuple(residue_shifts),
        target_atoms=((0,), (1,), (3,)),
        mean_shift_percent=tuple(residue_shifts.values()),
        aggregate_essa=aggregate_essa,
    )
    apop = SimpleNamespace(
        attribution={"operation": "apop"},
        metadata=metadata,
        parameters={"hydrophobic_descriptor": "explicit"},
        targets=("b", "a"),
        target_atoms=((3,), (1, 0)),
        mean_shift_percent=(10, 3),
        score=(-100, 100),
    )
    sites = {"a": (0, 2), "b": (3,), "c": (4,)}
    return receptor, sites, essa, apop


def test_spectral_evidence_validates_group_projection_and_retains_coverage(scans):
    receptor, sites, essa, apop = scans
    result = assess_spectral_site_evidence(receptor, sites, essa=essa, apop=apop)
    assert result.sites == sites
    assert result.ranks == {
        "essa_mean_shift": {"a": 1, "b": 2, "c": None},
        "apop_mechanical_shift": {"b": 1, "a": 2, "c": None},
    }
    assert result.measurements["essa_mean_shift"]["a"].score.value == 3.0
    assert result.measurements["essa_mean_shift"]["a"].score.unit == "percent"
    assert result.measurements["apop_mechanical_shift"]["b"].score.value == 10
    assert all(
        entries["c"].missing_groups == (3,) for entries in result.measurements.values()
    )
    assert result.scans["essa_mean_shift"]["parameters"] == {"reference_modes": 10}


def test_incomplete_pocket_shift_is_visible_and_unranked(scans):
    receptor, sites, _, apop = scans
    apop.target_atoms = ((3,), (1,))
    result = assess_spectral_site_evidence(receptor, sites, apop=apop)
    assert result.measurements["apop_mechanical_shift"]["a"].missing_groups == (0,)
    assert result.ranks["apop_mechanical_shift"]["a"] is None


def test_spectral_evidence_rejects_mismapped_axes(scans):
    receptor, sites, essa, apop = scans
    essa.target_atoms = ((1,), (0,), (3,))
    with pytest.raises(ValueError, match="unique modeled residue"):
        assess_spectral_site_evidence(receptor, sites, essa=essa)
    apop.target_atoms = ((0,), (1, 0))
    with pytest.raises(ValueError, match="declared site groups"):
        assess_spectral_site_evidence(receptor, sites, apop=apop)


def test_consensus_reranks_the_shared_cohort_and_preserves_ties_and_missing_evidence():
    consensus = combine_site_ranks(
        {
            "prs": {"one": 1, "excluded": 2, "two": 3, "three": 3},
            "essa": {"one": 3, "excluded": None, "two": 1, "three": 2},
        }
    )
    assert consensus.comparable_ranks == {
        "prs": {"one": 1, "two": 2, "three": 2},
        "essa": {"two": 1, "three": 2, "one": 3},
    }
    assert consensus.rank_sums == {"one": 4, "two": 3, "three": 4}
    assert consensus.attribution["references"][0]["id"] == "allomt:borda:1784:elections"
    assert consensus.excluded_sites == {"excluded": ("essa",)}
    assert consensus.ranks == {"two": 1, "one": 2, "three": 2, "excluded": None}


def test_consensus_handles_disjoint_coverage_and_rejects_different_site_axes():
    result = combine_site_ranks(
        {"prs": {"a": 1, "b": None}, "apop": {"a": None, "b": 1}}
    )
    assert result.rank_sums == {}
    assert result.ranks == {"a": None, "b": None}
    with pytest.raises(ValueError, match="same sites"):
        combine_site_ranks({"prs": {"a": 1}, "apop": {"b": 1}})
