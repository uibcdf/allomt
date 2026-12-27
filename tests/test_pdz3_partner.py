"""Guard matching and evidence limits for PSD-95 PDZ3 (#43)."""

from itertools import product
from math import log
from pathlib import Path
from runpy import run_path

import pytest


@pytest.fixture
def study():
    module = run_path(
        str(Path(__file__).resolve().parents[1] / "examples/replay_pdz3_partner.py")
    )
    plan = module["_pinned"]("protocol", module["_PLAN_SHA"])
    data = module["_pinned"]("observations", module["_OBS_SHA"])
    return module, plan, data


def test_published_affinity_cycles_and_all_extreme_combinations(study):
    module, plan, data = study
    plan["assay"]["rows"].reverse()
    result = module["_score"](plan, data)["affinity"]
    assert result["Kd_T2F_over_CRIPT"] == pytest.approx(
        {"WT": 45, "G330T": 1.8 / 2.2, "H372A": 1.9 / 26.9, "G330T/H372A": 0.5 / 22.1}
    )

    def cycles(signs):
        wt, a, b, ab, w2, a2, b2, ab2 = [
            x + s * dx
            for x, dx, s in zip(
                (0.8, 2.2, 26.9, 22.1, 36, 1.8, 1.9, 0.5),
                (0.09, 0.33, 6.3, 2.6, 2.1, 0.33, 0.3, 0.05),
                signs,
                strict=True,
            )
        ]
        c, t = wt * ab / (a * b), w2 * ab2 / (a2 * b2)
        return log(c), log(t), log(t / c)

    extremes = [cycles(s) for s in product((-1, 1), repeat=8)]
    estimates = cycles([0] * 8)
    for i, series in enumerate(
        (result["D_ln_Kd"]["CRIPT"], result["D_ln_Kd"]["T-2F"], result["D_ln_ratio"])
    ):
        bounds = [row[i] for row in extremes]
        assert series == pytest.approx([estimates[i], min(bounds), max(bounds)])


def test_reject_duplicate_missing_or_nonpositive_affinity(study):
    module, plan, _ = study
    assay = plan["assay"]
    rows = assay["rows"]
    for bad in (
        rows[:-1],
        rows + [rows[0]],
        rows[:-1] + [["G330T/H372A", "CRIPT", 1, 0.5]],
        rows[:-1] + [["G330T/H372A", "T-2F", 0.5, 0.5]],
    ):
        with pytest.raises(ValueError):
            module["_affinities"]({**assay, "rows": bad})
    with pytest.raises(ValueError, match="micromolar"):
        module["_affinities"]({**assay, "unit": "M"})


def test_missing_structure_does_not_discard_measurement_or_invent_cycle(study):
    module, _, _ = study
    result = module["run"]()
    assert result["missing_structures"] == {
        "free": ["H372A", "G330T/H372A"],
        "CRIPT": ["G330T/H372A"],
        "T-2F": [],
    }
    assert (
        result["mechanics"]["free_cycle"] is result["mechanics"]["CRIPT_cycle"] is None
    )
    assert result["affinity"]["D_ln_Kd"]["CRIPT"][2] < 0
    assert result["affinity"]["D_ln_Kd"]["T-2F"][1] > 0
    observed = result["mechanics"]["observed"]
    assert len(observed) == 7
    assert all(
        row["C-B"] < 0 and 372 in row["contacting_endpoints"]
        for row in observed.values()
    )
    assert {
        code for code, row in observed.items() if 330 in row["contacting_endpoints"]
    } == {"5HED", "5HEY", "5HF1", "5HFF"}
    assert result["independent_remote_support"] is None


def test_peptide_coverage_explains_the_shift_with_the_loop_fixed(study):
    module, plan, data = study
    report = module["_score"](plan, data)
    for label, expected in (("loop_A", 2.1702503931), ("loop_B", 0.7991712161)):
        panel = report["mechanics"]["T-2F"][label]
        assert len(panel["cycles"]) == 4
        effects = panel["coverage_effects"]
        for term in ("D(C)", "D(C-B)"):
            assert effects[term] == pytest.approx(
                {"peptide_only": expected, "receptor_only": 0, "interaction": 0},
                abs=1e-8,
            )
        assert effects["D(B)"]["peptide_only"] == 0
    for label, expected in (("observed", -0.026942837), ("shared", -0.00583215)):
        assert report["provider_quartet_reference"][label]["D(C)"] == pytest.approx(
            expected, abs=1e-8
        )


def test_loop_and_coverage_reverse_the_mobile_contrast_only_after_subtraction(study):
    module, _, _ = study
    mechanics = module["run"]()["mechanics"]
    assert mechanics["direction_across_all_choices"] == {
        "D(B)": "unresolved",
        "D(C)": "negative",
        "D(C-B)": "unresolved",
    }
    for loop, expected in (
        ("loop_A", (-37.2115954753, -35.0413450822)),
        ("loop_B", (-0.0790733147, 0.7200979014)),
    ):
        for row in mechanics["T-2F"][loop]["cycles"]:
            assert row["D(C)"] < 0
            assert row["D(C-B)"] == pytest.approx(
                expected[row["peptide"] == "shared"], abs=1e-8
            )
            assert row["D(C)"] == pytest.approx(row["D(B)"] + row["D(C-B)"])


def test_reject_crossed_ligands_mutations_and_coverage(study):
    module, plan, data = study
    t2f = plan["panel"]["T-2F"]
    t2f[1], t2f[2] = t2f[2], t2f[1]
    with pytest.raises(ValueError, match="receptor or peptide"):
        module["_score"](plan, data)
    t2f[1], t2f[2] = t2f[2], t2f[1]
    data["structures"]["5HEB"]["peptide_7"] = "PHE"
    with pytest.raises(ValueError, match="receptor or peptide"):
        module["_score"](plan, data)
    data["structures"]["5HEB"]["peptide_7"] = "THR"
    data["structures"]["5HFF"]["excluded"][1].pop()
    with pytest.raises(ValueError, match="shared coverage"):
        module["_score"](plan, data)


def test_alternate_loop_preserves_identities_and_physical_check(study):
    module, plan, data = study
    alternate = data["loop_B"]
    alternate["nodes"][0] += 1
    with pytest.raises(ValueError, match="changed the map"):
        module["_score"](plan, data)
    alternate["nodes"][0] -= 1
    alternate["shared"]["C"]["observed"] = alternate["shared"]["B"] + 1
    with pytest.raises(ValueError, match="fluctuations"):
        module["_score"](plan, data)


def test_tolerance_does_not_relax_identity_or_decide_near_zero(study):
    module, plan, _ = study
    tol = plan["model"]["absolute_tolerance"]
    assert module["_direction"]([1, tol], tol) == "unresolved"
    assert module["_direction"]([-1, -tol], tol) == "unresolved"
    expected = {"nodes": [117, 58], "B": 1.0}
    module["_verify"](expected, {**expected, "B": 1 + tol / 2}, tol)
    for changed in ({"B": 1.0001}, {"B": float("nan")}, {"nodes": [117, 59]}):
        with pytest.raises(ValueError, match="changed"):
            module["_verify"](expected, {**expected, **changed}, tol)
    with pytest.raises(ValueError, match="unexpected"):
        module["_pinned"]("observations", module["_PLAN_SHA"])
