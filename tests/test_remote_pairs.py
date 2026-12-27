"""The same remote pair must clear the gain bound in every required model."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

import pytest


@pytest.fixture
def study():
    return run_path(
        str(Path(__file__).resolve().parents[1] / "examples/scan_remote_pairs.py")
    )


def test_reproduce_populations_and_gain_ceilings(study):
    report = study["run"]()
    assert not report["experimental_values_used"]
    assert report["min_gain_factor"] == 1.02
    h = report["systems"]["HiSiaP"]
    s = report["systems"]["SBD2"]
    assert h["primary"] == "306.A" and s["primary"] == "484.A"
    assert (h["outside_common_span"], s["outside_common_span"]) == (0, 393)
    for system, key, n, nb, ni, peak in (
        (h, "306.A", 16653, 751, 0, 1.01377051),
        (h, "306.B", 16653, 753, 0, 1.01378993),
        (h, "common", 16653, 751, 0, 1.01377051),
        (s, "484.A", 8778, 548, 42, 1.01292719),
        (s, "484.B", 8778, 546, 44, 1.01322401),
        (s, "481.A", 8385, 548, 42, 1.01293057),
        (s, "481.B", 8385, 545, 44, 1.01322688),
        (s, "common", 8385, 543, 42, 1.01292719),
    ):
        row = system["maps"][key]
        assert row["pairs"] == n
        assert row["counts"]["both"] == {"B": nb, "I": 0, "joint": 0}
        assert row["counts"]["12"]["I"] == ni
        assert row["counts"]["14"]["I"] == 0
        assert row["maxima"]["both"]["I"][0] == pytest.approx(peak, abs=1e-8)
        assert row["joint_fraction"] == 0
    assert s["maps"]["484.A"]["counts"]["12"]["joint"] == 40


def test_same_pair_at_both_cutoffs_and_against_both_baselines(study):
    scores = {
        (1, 2): [(1.1, 1.1), (1, 1)],
        (1, 3): [(1, 1), (1.1, 1.1)],
        (2, 3): [(1.03, 1.01), (1.02, 1.04)],
    }

    def summarize():
        entry = study["_summarize"](scores, [12, 14], 1.02)
        return study["_counts"](entry, [1, 2, 3], [12, 14], 1.02)

    row = summarize()
    assert row["counts"]["both"] == {"I": 1, "B": 0, "joint": 0}
    assert row["maxima"]["both"]["joint"] == [1.01, [2, 3]]
    scores[2, 3][0] = (1.03, 1.02)
    assert summarize()["joint_fraction"] == 1 / 3


def _small_panel():
    plan = {
        "model": {"cutoffs_angstrom": [12, 14]},
        "locations": ["A", "B"],
        "decision": {"min_gain_factor": 1.02},
        "systems": {
            "sample": {"first": 1, "references": [["A", 5], ["B", 4]], "last": 5}
        },
    }
    previous = {
        "systems": {
            "sample": {
                "geometry": {
                    "A": {"springs": [2], "contacts": []},
                    "B": {"springs": [], "contacts": []},
                }
            }
        }
    }
    rows = []
    for last in (5, 4):
        for alt in ("A", "B"):
            for i, j in combinations([n for n in (1, 3, 4, 5) if n <= last], 2):
                for cutoff in (12, 14):
                    # Each alternative favours a different pair. The terminal
                    # position also passes, but is absent in the shorter map.
                    hit = (i, j) == ((1, 3) if alt == "A" else (3, 4)) or j == 5
                    rows.append(
                        (
                            "sample",
                            last,
                            alt,
                            i,
                            j,
                            cutoff,
                            "angstrom",
                            "dimensionless",
                            1,
                            1,
                            0.9 if hit else 1,
                        )
                    )
    return plan, previous, rows


def test_alternatives_intersect_by_author_id_and_terminal_loss_is_separate(
    study, tmp_path
):
    plan, previous, rows = _small_panel()
    path = tmp_path / "pairs.csv.gz"
    study["_write_table"](path, rows)
    data = study["_measurements"](plan, previous, study["_read_table"](path))
    sample = study["_report"](plan, previous, data)["systems"]["sample"]
    assert sample["outside_common_span"] == 3
    maps = sample["maps"]
    assert maps["5.A"]["counts"]["both"]["joint"] == 4
    assert (
        maps["4.A"]["counts"]["both"]["joint"]
        == maps["4.B"]["counts"]["both"]["joint"]
        == 1
    )
    assert maps["common"]["pairs"] == 3
    assert maps["common"]["counts"]["both"]["joint"] == 0
    with pytest.raises(FileExistsError):
        study["_write_table"](path, rows)
    with pytest.raises(ValueError, match="unexpected projection table"):
        study["run"](table=path)


def test_input_integrity_and_units(study):
    plan, previous, rows = _small_panel()
    measure = study["_measurements"]
    for bad in (rows[1:], rows[:-1], rows + [rows[-1]], [rows[1], *rows[1:]]):
        with pytest.raises(ValueError, match="misordered|extra"):
            measure(plan, previous, bad)
    for index, value in [
        (6, "nm"),
        (7, "angstrom"),
        (8, 0),
        (9, float("nan")),
        (10, 1.1),
    ]:
        modified = list(rows[0])
        modified[index] = value
        with pytest.raises(ValueError, match="units|variances"):
            measure(plan, previous, [tuple(modified), *rows[1:]])
    data = measure(plan, previous, rows)
    with pytest.raises(ValueError, match="unit"):
        study["_report"](plan, previous, dict(data, distance_unit="nm"))
    data["systems"]["sample"]["5.A"]["patterns"][0]["count"] += 1
    with pytest.raises(ValueError, match="population"):
        study["_report"](plan, previous, data)
