"""Guards for the evidence and controls in AlloMT's second validation round."""

import os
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
        pytest.skip("Set ALLOMT_MILESTONE_DATA to the checksum-verified shared inputs")
    return Path(path)


def test_accession_hits_do_not_imply_curated_measurements(shared):
    pytest.importorskip("sabueso")
    from find_target_allostery_evidence import study

    path = shared / "references/independent_allostery/target-mentions.sqlite"
    rows = study(path, ("P30613", "P14618", "P35557"))["targets"]
    assert [row["review_status"] for row in rows] == [
        "verified",
        "verified",
        "no_curated_observations",
    ]
    assert rows[-1]["assertions"] == []
    for row in rows:
        mention = row["mention_lookup"]["source_record"]
        assert mention["record"]["hitCount"] > len(mention["record"]["articles"])
        (entry,) = mention["acquisition_trace"]["records"]
        assert entry["access"] == "replay" and entry["network_attempts"] == 0


def test_laci_point_gain_does_not_clear_the_resampling_margin(shared):
    from compare_laci_paired_transfer import evaluate

    result = evaluate(shared / "references/independent_allostery/laci-compiled.csv")
    assert result["training_dates"] == ["20180402", "20180407", "20180409"]
    assert [row["date"] for row in result["reserved_dates"]] == [
        "20190312",
        "20190313",
        "20190314",
    ]
    assert all(
        row["predicted_direction"] == row["observed_direction"] == "increased"
        for row in result["reserved_dates"]
    )
    assert result["mean_gain"] == pytest.approx(0.3048791076)
    assert result["resampling_draws"] == 27
    assert not result["useful_gain_supported_by_resampling"]


def test_a577i_holdout_favors_two_parameter_changes(shared):
    from compare_hsp90_videos import STUDIES, run

    path = shared / "references/hsp90_aha1/elife-57180-fig2-data1-v1.zip"
    result, _ = run(path, STUDIES["a577i"])
    assert result["training_fit"]["reference"] == pytest.approx(
        (0.1292819177, 0.8075592197)
    )
    assert result["training_fit"]["treated"] == pytest.approx(
        (0.3426707658, 0.5679099880)
    )
    for row in result["heldout"].values():
        models = row["models"]
        assert set(models["both"]["by_video"]) == {0, 2, 4}
        assert min(models, key=lambda label: models[label]["mean_brier"]) == "both"


def test_pdz2_paths_and_currents_have_an_independent_amide_endpoint(shared):
    pytest.importorskip("gemmi")
    pytest.importorskip("elastnetmt")
    from compare_pdz2_route_reporters import predict, score

    forecast = predict(shared / "structures")
    assert forecast["endpoints"] == ((18, "LEU"), (47, "GLU"))
    assert len(forecast["scores"]) == 75
    result = score(forecast, shared / "references/independent_allostery")
    assert result["common_coverage"] == 69
    methods = result["methods"]
    assert (
        methods["weighted_current"]["mean_shift_ppm"]
        == methods["unit_current"]["mean_shift_ppm"]
    )
    assert methods["degree"]["mean_shift_ppm"] == pytest.approx(0.2981740846)
    assert methods["degree"]["cutoff_tie"]


def test_unscored_clade_does_not_become_zero_association(monkeypatch):
    pytest.importorskip("scipy")
    from compare_gck_covariation import score

    monkeypatch.setattr(
        "compare_gck_covariation.observed_losses",
        lambda *_: {10: (0.1, 2), 15: (0.5, 3), 20: (0.9, 2)},
    )
    forecast = {
        "reference": "A" * 20,
        "clades": {
            "mammals": {
                "predictions": {
                    i: {
                        "covariation": i,
                        "conservation": -i,
                        "proximity": 0.0,
                    }
                    for i in (10, 15, 20)
                }
            },
            "ray-finned fish": {"predictions": {}},
        },
    }
    result = score(forecast, ROOT)
    assert result["mammals"]["within_clade"]["spearman"] == {
        "covariation": 1.0,
        "conservation": -1.0,
        "proximity": None,
    }
    assert result["mammals"]["common"]["positions"] == 0
    assert result["ray-finned fish"]["within_clade"]["spearman"]["covariation"] is None


@pytest.mark.parametrize(
    "case, expected",
    [
        (
            "androgen_bf3",
            (("geometry", 8), ("functional_prs", 10), ("control_contrast", 1)),
        ),
        (
            "hif2_pasb",
            (("geometry", 1), ("functional_prs", 1), ("control_contrast", 11)),
        ),
    ],
)
def test_new_structural_families_use_the_same_candidates(
    shared, tmp_path, case, expected
):
    import json

    pytest.importorskip("topomt")
    pytest.importorskip("elastnetmt")
    from evaluate_design_panel import main

    report = tmp_path / "family.json"
    assert (
        main(
            shared / "structures",
            report,
            ROOT / "devguide/validation/second_family_holdout.json",
            case_id=case,
        )
        == 0
    )
    (row,) = json.loads(report.read_text())["results"]
    assert (
        tuple((r["method"], r["best_rank"]) for r in row["recovery"]["rankings"])
        == expected
    )
    (ref,) = row["recovery"]["references"]
    assert ref["expected_groups"] == len(ref["mapped_groups"])
