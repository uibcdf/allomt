"""Guards for curation boundaries, control normalization and frozen comparisons."""

import csv
import hashlib
import json
import os
from dataclasses import asdict, replace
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
        pytest.skip("Set ALLOMT_MILESTONE_DATA to the checksum-verified inputs")
    return Path(path)


def test_custom_curation_roundtrips_and_replays_original_source(shared, tmp_path):
    pytest.importorskip("sabueso")
    ackredit = pytest.importorskip("ackredit")
    from find_target_allostery_evidence import curated_rows, study

    import allomt

    (original,) = curated_rows()["P30613"]
    path = tmp_path / "curation.json"
    path.write_text(
        json.dumps(
            {
                "schema": "allomt.target-curation@1",
                "targets": {"P30613": [asdict(original)]},
            }
        )
    )
    loaded = curated_rows(path)
    assert loaded["P30613"] == (original,)
    with ackredit.session("custom reviewed target"), allomt.attribution():
        result = study(
            shared / "references/independent_allostery/target-mentions.sqlite",
            ("P30613",),
            curations=loaded,
        )
    (target,) = result["targets"]
    dossier = target["dossier"]
    assert dossier["status"] == "curated_evidence"
    assert dossier["attribution"]["status"] == "recorded"
    saved = ackredit.Attribution.from_dict(dossier["attribution"]["ackredit"])
    assert "10.1002/humu.23231" in saved.report("bibtex")
    assert "1177728069" not in saved.report("bibtex")


def test_bad_curation_stops_before_retrieval(monkeypatch):
    pytest.importorskip("sabueso")
    from find_target_allostery_evidence import curated_rows, query_target

    def forbidden(*args, **kwargs):
        pytest.fail("invalid curation reached retrieval")

    monkeypatch.setattr("sabueso.tools.db.europepmc.get_mentions", forbidden)
    (row,) = curated_rows()["P30613"]
    with pytest.raises(ValueError, match="requested target"):
        query_target(None, "P35557", 12, (row,))
    with pytest.raises(ValueError, match="doi:"):
        query_target(None, "P30613", 12, (replace(row, source_id="unresolved"),))


def test_grb2_duplicate_wt_rows_are_calibration_not_replicates(tmp_path, monkeypatch):
    import compare_grb2_interventions as case

    fields = (
        "Nham_aa",
        "dataset_binding",
        "dataset_folding",
        "aa_seq",
        "fitness",
        "SE",
        "id",
    )
    wt = case.REFERENCE + "*"
    mutant = "A" + wt[1:]
    controls = [(0, 0, 1, wt, 0.02, 0.01, "-0-"), (0, 1, 0, wt, -0.01, 0.01, "-0-")]
    variants = [
        (1, 0, 1, mutant, 0.02, 0.01, "T1A"),
        (1, 1, 0, mutant, -0.21, 0.01, "T1A"),
    ]
    path = tmp_path / "model_data.txt"

    def write(rows):
        with path.open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(fields)
            writer.writerows(rows)
        monkeypatch.setitem(
            case.DIGESTS, path.name, hashlib.sha256(path.read_bytes()).hexdigest()
        )

    write(controls + variants)
    result = case.observed(tmp_path)
    assert result[1]["loss"] == pytest.approx(0.2)
    assert result[1]["substitutions"] == 1
    write(controls * 20 + variants)
    assert case.observed(tmp_path) == result
    write(controls + variants * 2)
    with pytest.raises(ValueError, match="repeated measured"):
        case.observed(tmp_path)
    write(controls + [(1, 0, 1, mutant, -0.3, 0.01, "T1A"), variants[1]])
    assert case.observed(tmp_path) == {}


def test_grb2_has_diverse_panels_but_no_gain_over_distance(shared):
    pytest.importorskip("scipy")
    from compare_grb2_interventions import evaluate, sequence_panels

    directory = shared / "references/predictive_allostery"
    panels = sequence_panels(directory)
    assert len(panels["animals"].sequences) == 37
    assert len(panels["fungi"].sequences) == 18
    assert set(panels["animals"].sequence_ids) & set(panels["fungi"].sequence_ids) == {
        "GRB2_HUMAN"
    }
    forecast = json.loads(
        (
            ROOT / "devguide/validation/predictive_planning/grb2-forecast.json"
        ).read_text()
    )
    result = evaluate(forecast, directory)
    assert len(result["routes"]["positions"]) == 30
    assert result["routes"]["substitutions"] == 171
    methods = result["routes"]["methods"]
    assert (
        methods["weighted_current"]["top_positions"]
        == methods["unit_current"]["top_positions"]
    )
    for panel in result["sequence_panels"].values():
        assert len(panel["positions"]) == 21
        assert (
            panel["methods"]["covariation"]["spearman"]
            < panel["methods"]["proximity"]["spearman"]
        )


def test_laci_keeps_date_pairs_and_both_uncertainty_axes(shared):
    from compare_laci_transfer_blocks import evaluate

    result = evaluate(shared / "references/independent_allostery/laci-compiled.csv")
    assert len(result["training_dates"]) == 4
    assert [len(row["reserved_dates"]) for row in result["targets"].values()] == [
        6,
        8,
        4,
    ]
    assert [
        row["useful_gain_supported_by_resampling"] for row in result["targets"].values()
    ] == [False, True, False]
    for row in result["targets"].values():
        assert not result["training_dates"].keys() & {
            r["date"] for r in row["reserved_dates"]
        }
    assert result["targets"]["Q21M"]["mean_gain"] == pytest.approx(0.4680010795)


def test_site_utility_retains_unavailable_pfk_in_coverage(shared):
    from compare_fast_site_methods import run

    result = run(shared)
    assert result["held_out_cases"] == 9
    assert result["coverage"]["geometry"]["ranked"] == 9
    assert result["coverage"]["functional_prs"]["unavailable_cases"] == ["bs_pfk"]
    assert result["paired_family_utility"]["families"] == 8
    assert (
        result["paired_family_utility"]["fixed"]["geometry"]["family_mean_top_three"]
        == 3 / 8
    )
    pfk = result["additional_cases"][-1]
    assert pfk["ranks"]["functional_prs"] is None
    assert pfk["measurement"]["peak_rss_kib"] is None
