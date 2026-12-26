"""Two BTS definitions on a common receptor and ranking (MolI/allomt#35)."""

import json
from pathlib import Path
from runpy import run_path

import pytest

from allomt import ReceptorContext, analyze_candidate_sites

_ROOT = Path(__file__).resolve().parents[1]
_REPLAY = run_path(str(_ROOT / "examples/replay_site_recovery_references.py"))
_RUN = _REPLAY["run"]


def test_source_labels_do_not_imply_shared_assembly_evidence():
    report = _RUN()
    assert report["pdb_assembly"] == 1
    assert report["ligand"] == {
        "ccd": "BTS",
        "author_chain": "B",
        "author_number": 401,
        "insertion_code": None,
    }
    road = report["references"]["ROAD 1SUX_B401BTS"]
    qbio = report["references"]["Q-BioLiP BL554375"]
    assert road["provider_assembly"] is None
    assert qbio["provider_assembly"] == "1sux_1"
    assert qbio["residues"] == [["A", "71", "ARG"], ["B", "102", "TYR"]]
    assert road["residues"][1] == ["A", "75", "PHE"]
    assert road["residues"][::2] == qbio["residues"]


def test_recorded_candidates_retain_original_atom_groups_and_common_rank_axes():
    data = json.loads((_REPLAY["_DATA"] / "site_recovery_candidates.json").read_bytes())
    analysis = _REPLAY["_recorded_analysis"](data)
    receptor = analysis.receptor
    assert receptor.source_id == _RUN()["apo"]["sha256"]
    assert (receptor.assembly, len(receptor.atom_groups)) == ("A+B", 3983)
    assert len(analysis.candidates) == 23
    for site in analysis.candidates:
        assert {receptor.atom_groups[i] for i in site.atoms} == set(site.groups)
    for ranks in analysis.ranks.values():
        assert ranks.keys() == {site.site_id for site in analysis.candidates}


@pytest.mark.parametrize(
    "source, count, exchanged_groups",
    [("ROAD 1SUX_B401BTS", 3, [316, 320]), ("Q-BioLiP BL554375", 2, [316])],
)
def test_distinguish_recovery_from_matching_both_chains(
    source, count, exchanged_groups
):
    report = _RUN()
    sites = report["candidates"]
    assert sites["POC-1"]["size"] == 22
    assert sites["POC-5"]["size"] == 8
    reference = report["references"][source]
    assert len(reference["residues"]) == count
    direct = reference["mappings"]["as_deposited"]
    swapped = reference["mappings"]["exchanged_subunits"]
    for row in (direct, swapped):
        assert row["coverage"] == 1
        assert all(c["coverage"] == 1 for c in row["by_source_chain"].values())
    assert direct["matched_sites"] == ("POC-1",)
    assert direct["both_chain_sites"] == ["POC-1"]
    (hit,) = direct["positive_overlaps"]
    assert hit["mapped_reference_recall"] == 1
    assert hit["jaccard"] == pytest.approx(count / 22)
    assert swapped["both_chain_sites"] == []
    hits = {h["site_id"]: h for h in swapped["positive_overlaps"]}
    assert hits.keys() == {"POC-1", "POC-5", "POC-18"}
    assert hits["POC-5"]["by_source_chain"] == {"A": exchanged_groups, "B": []}
    assert hits["POC-5"]["jaccard"] == pytest.approx((count - 1) / 9)
    assert hits["POC-5"]["mapped_reference_recall"] == pytest.approx(
        (count - 1) / count
    )
    pooled = reference["equivalent_mappings"]
    assert pooled["matched_sites"] == swapped["matched_sites"] == ("POC-5",)
    assert pooled["rankings"] == swapped["rankings"]
    assert {r["method"]: r["best_rank"] for r in pooled["rankings"]} == {
        "geometry": 5,
        "functional_prs": 3,
        "control_contrast": 16,
    }
    for result, method in ((direct, "geometry"), (pooled, "functional_prs")):
        assert [
            r["method"] for r in result["rankings"] if r["outcome"] == "recovered"
        ] == [method]


def _control(residues, targets):
    analysis = analyze_candidate_sites(
        {},
        receptor=ReceptorContext("control", "A+B", (0, 1, 2, 3, 4)),
        sites={"full": (0, 1, 2), "pair": (0, 2)},
        geometry_scores={"full": 2, "pair": 1},
        functional_atoms=(3,),
        control_regions={"control": (4,)},
    )
    return _REPLAY["_evaluate"](
        analysis,
        "control",
        residues,
        {"direct": {"A": "A", "B": "B"}},
        targets,
        {"top_k": 1},
    )["mappings"]["direct"]


def test_dropping_one_position_can_change_the_matched_candidate_and_outcome():
    residues = [("A", "1", "ARG"), ("A", "2", "PHE"), ("B", "3", "TYR")]
    targets = {key: i for i, key in enumerate(residues)}
    full = _control(residues, targets)
    pair = _control(residues[::2], targets)
    assert full["matched_sites"] == ("full",)
    assert pair["matched_sites"] == ("pair",)
    assert full["rankings"][0]["outcome"] == "recovered"
    assert pair["rankings"][0]["outcome"] == "rank_miss"


def test_overall_coverage_can_qualify_while_one_chain_is_unresolved():
    residues = [("A", "1", "ARG"), ("B", "3", "TYR")]
    partial = _control(residues, {residues[0]: 0})
    assert partial["coverage"] == 0.5
    assert partial["matched_sites"] == ("pair",)
    assert partial["by_source_chain"]["B"] == {
        "target": "B",
        "coverage": 0,
        "mapped_groups": [],
        "unmapped": [("3", "TYR")],
    }
    assert partial["both_chain_sites"] is None
    assert all(h["both_chains"] is None for h in partial["positive_overlaps"])
    unresolved = _control(residues, {})
    assert unresolved["rankings"][0]["outcome"] == "reference_unresolved"
    assert unresolved["both_chain_sites"] is None


def test_chain_check_retains_missing_positions_and_rejects_a_substitution():
    case = {"chain_maps": {"direct": {"A": "A", "B": "B"}}}
    bound = {("A", "2", "ALA"), ("A", "3", "SER"), ("B", "3", "SER")}
    common = bound - {("A", "2", "ALA")}
    verify = _REPLAY["_correspondence"]
    assert verify(bound, common, case)["direct"]["A"]["unmapped"] == [("2", "ALA")]
    with pytest.raises(ValueError, match="correspondence B to B"):
        verify(bound, {("A", "3", "SER"), ("B", "3", "THR")}, case)


def test_changed_sabueso_comparison_is_rejected(tmp_path):
    changed = tmp_path / "comparison.json"
    changed.write_text("{}")
    with pytest.raises(ValueError, match="changed input"):
        _RUN(comparison=changed)


def test_provider_drift_cannot_replace_the_frozen_ranks(monkeypatch, tmp_path):
    def changed_ranks(case, protocol, structures):
        snapshot = json.loads(
            (_REPLAY["_DATA"] / "site_recovery_candidates.json").read_bytes()
        )
        snapshot["ranks"]["geometry"]["POC-1"] = 2
        return snapshot

    monkeypatch.setitem(_RUN.__globals__, "_rebuild", changed_ranks)
    with pytest.raises(ValueError, match="candidates or ranks changed"):
        _RUN(structures=tmp_path)
