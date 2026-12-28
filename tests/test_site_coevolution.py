"""Check family-level association, reference indexing and branch-specific credit."""

from collections import Counter
from dataclasses import replace
from itertools import combinations, product
from math import fsum, log2
from pathlib import Path

import pytest

import allomt
from allomt import ProteinAlignment, ResidueIdentity, assess_site_coevolution

APC = "doi:10.1093/bioinformatics/btm604"
WEIGHTS = "doi:10.1073/pnas.1111471108"
INFO = "doi:10.1002/047174882x.ch2"


@pytest.fixture(scope="module")
def example():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
        import compare_site_coevolution

        return compare_site_coevolution


def alignment(rows, reference=0):
    ids = tuple(f"s{i}" for i in range(len(rows)))
    residues = tuple(
        None if x == "-" else ResidueIdentity("A", str(10 + i), x)
        for i, x in enumerate(rows[reference])
    )
    return ProteinAlignment(ids[reference], ids, rows, residues, "synthetic family")


def score(a, **options):
    return assess_site_coevolution(
        a, site=a.residues[:1], functional=a.residues[1:2], **options
    )


def test_pair_specific_association_and_common_lineage(example):
    study = example.run()
    paired = study["two pairs"]
    assert paired.mean_information_bits == pytest.approx(1 / 3)
    assert [p.information_bits for p in paired.pairs] == [1, 0, 0, 1]
    assert [p.corrected_bits for p in paired.pairs] == pytest.approx(
        [2 / 3, -1 / 3, -1 / 3, 2 / 3]
    )
    assert all(
        p.information_bits == 1 and p.corrected_bits == 0
        for p in study["common lineage"].pairs
    )
    # Defining lineages by the first synthetic factor makes the same
    # apparent association untestable within either lineage.
    for k in ("within A", "within C"):
        p = study[k].pairs[0]
        assert p.status == "conserved" and p.information_bits == 0
        assert p.corrected_bits is None
    unequal = study["two vs four"]
    assert unequal.mean_information_bits == pytest.approx(7 / 15)
    assert [p.corrected_bits for p in unequal.pairs] == pytest.approx(
        [32 / 35, -9 / 35, -9 / 35, 8 / 35]
    )


def _entropy(values):
    counts = Counter(values)
    return fsum(n * log2(len(values) / n) for n in counts.values()) / len(values)


def test_duplicates_can_couple_independent_factors(example):
    study = example.run()
    over, weighted = study["oversampled"], study["weighted"]
    assert over.effective_sequences == 12 and weighted.effective_sequences == 4
    assert weighted.weights == (1 / 9, 1, 1, 1) + (1 / 9,) * 8
    assert weighted.pairs == study["two pairs"].pairs
    expected = 2 * _entropy("A" * 10 + "C" * 2) - _entropy("A" * 9 + "CDE")
    assert over.pairs[1].information_bits == pytest.approx(expected)
    assert weighted.pairs[1].information_bits == 0


def test_nontransitive_neighbors_against_expanded_entropy_tables():
    rows = ("AAAAAA", "CAAAAA", "CCAAAA", "CCCCAA")
    a = alignment(rows)
    r = assess_site_coevolution(a, site=a.residues[::2], functional=a.residues[1::2])
    assert r.weights == (1 / 2, 1 / 3, 1 / 2, 1)
    assert r.effective_sequences == pytest.approx(7 / 3)
    expanded = [
        row for row, n in zip(rows, [3, 2, 3, 6], strict=True) for _ in range(n)
    ]
    cols = list(zip(*expanded, strict=True))
    matrix = {}
    for i, j in combinations(range(6), 2):
        matrix[i, j] = matrix[j, i] = (
            _entropy(cols[i])
            + _entropy(cols[j])
            - _entropy(tuple(zip(cols[i], cols[j], strict=True)))
        )
    grand = fsum(matrix.values()) / 30
    assert r.mean_information_bits == pytest.approx(grand)
    means = [fsum(matrix[i, j] for j in range(6) if i != j) / 5 for i in range(6)]
    for c, col in zip(r.columns, cols, strict=True):
        assert c.entropy_bits == pytest.approx(_entropy(col))
        assert c.mean_information_bits == pytest.approx(means[c.index])
    for p in r.pairs:
        i, j = p.site_column, p.functional_column
        assert p.information_bits == pytest.approx(matrix[i, j])
        if p.status == "scored":
            assert p.background_bits == pytest.approx(means[i] * means[j] / grand)
        else:
            assert p.status == "conserved" and p.background_bits is None


def test_strict_threshold_uses_only_common_columns():
    # Excluding the two gap-containing columns leaves exactly 4/5 matches.
    a = alignment(("AAAAA-A", "CAAAAC-"))
    assert score(a).weights == (1, 1)
    assert score(alignment(("AAAAAA", "CAAAAA"))).weights == (0.5, 0.5)


def test_unmapped_background_columns_and_reference_identity_are_preserved():
    a = alignment(("AAAACC", "AACCAA", "CCAAAA", "CCCCCC"), reference=1)
    x, y, *_ = a.residues
    x = replace(x, residue_id="10B")
    y = replace(y, chain_id="B", residue_id="10B")
    mapped = replace(a, residues=(x, y, None, None, None, None))
    expected = score(a)
    result = score(mapped)
    assert result.pairs[0].site == x and result.pairs[0].functional == y
    assert result.pairs[0].corrected_bits == expected.pairs[0].corrected_bits
    assert result.columns[2].residue is None and result.columns[2].entropy_bits == 1
    assert result.alignment.reference_id == "s1"
    rev = assess_site_coevolution(mapped, site=[y], functional=[x])
    assert result.pairs[0].corrected_bits == rev.pairs[0].corrected_bits


def test_gapped_missing_and_conserved_pairs_are_distinct():
    a = alignment(("AC-DA", "CCD-A", "ADDDA"))
    x, y, _, g, c = a.residues
    missing = ResidueIdentity("A", "99", "W")
    r = assess_site_coevolution(a, site=[x], functional=[g, missing, c, y])
    assert [p.status for p in r.pairs] == ["gapped", "unmapped", "conserved", "scored"]
    assert [p.functional_column for p in r.pairs] == [3, None, 4, 1]
    assert [col.non_gap_rows for col in r.columns] == [3, 3, 2, 2, 3]
    assert r.columns[2].entropy_bits is r.columns[3].mean_information_bits is None
    assert r.pairs[0].information_bits is r.pairs[1].information_bits is None
    assert r.columns[4].entropy_bits == 0
    assert r.pairs[3].corrected_bits is not None


def test_degenerate_background_keeps_available_raw_information():
    two = score(alignment(("AA", "CC")))
    assert two.pairs[0].information_bits == 1
    assert two.pairs[0].status == "insufficient_columns"
    independent = score(alignment(tuple(map("".join, product("AC", repeat=3)))))
    assert independent.pairs[0].status == "zero_background"
    assert independent.mean_information_bits == 0
    for r in (two, independent):
        assert r.pairs[0].corrected_bits is None
    one = score(alignment(("AA", "C-")))
    assert one.mean_information_bits is None
    assert one.columns[0].entropy_bits == 1
    empty = score(alignment(("AA-", "--C")))
    assert empty.weights is empty.effective_sequences is None
    assert empty.pairs[0].status == "gapped"
    assert not empty.attribution["references"]


@pytest.mark.parametrize(
    "change",
    [
        {"sequence_ids": ("r", "r")},
        {"sequence_ids": ("s0", " ")},
        {"sequence_ids": ("s0",)},
        {"sequences": ("AA", "A")},
        {"sequences": ("AA", "AX")},
        {"sequences": ("AA", "--")},
        {"sequences": ("AA", "aa")},
        {"reference_id": "missing"},
        {"provenance": " "},
        {"residues": (None,)},
        {"residues": (ResidueIdentity("A", "1", "A"),) * 2},
        {"residues": (None, ResidueIdentity("A", "1", "Y"))},
        {"residues": (None, ResidueIdentity("A", "1", "ALA"))},
        {"residues": (None, "A")},
    ],
)
def test_reject_invalid_alignments(change):
    with pytest.raises(ValueError):
        replace(alignment(("AA", "CC")), **change)


def test_freeze_input_and_validate_selections():
    rows = ["AA", "CC"]
    a = alignment(rows)
    rows.clear()
    assert a.sequences == ("AA", "CC")
    x, y = a.residues
    for site, func in [
        ([], [y]),
        ([x], []),
        ([x, x], [y]),
        ([x], [x]),
        ([x], [replace(y, residue_name="G")]),
        ([None], [y]),
    ]:
        with pytest.raises(ValueError):
            assess_site_coevolution(a, site=site, functional=func)
    with pytest.raises(TypeError, match="ordered"):
        assess_site_coevolution(a, site={x}, functional=[y])
    with pytest.raises(TypeError, match="boolean"):
        score(a, reweight=1)
    with pytest.raises(TypeError, match="ProteinAlignment"):
        assess_site_coevolution(None, site=[x], functional=[y])


def test_real_credit_only_for_executed_criteria():
    ackredit = pytest.importorskip("ackredit")
    a = alignment(("AAAA", "AACC", "CCAA", "CCCC"))
    offline = score(a)
    assert offline.attribution["status"] == "offline"
    assert {v["id"] for v in offline.attribution["references"]} == {APC, WEIGHTS, INFO}
    with (
        ackredit.session("evolution"),
        allomt.attribution(),
        ackredit.capture("comparison") as run,
    ):
        for inp, weight, expected in [
            (a, True, {WEIGHTS, INFO, APC}),
            (a, False, {INFO, APC}),
            (alignment(("AA", "CC")), True, {WEIGHTS, INFO}),
            (alignment(("AAAA", "AAAA")), False, {INFO}),
            (alignment(("AA-", "--C")), True, set()),
        ]:
            record = score(inp, reweight=weight).attribution
            assert record["status"] == "recorded"
            saved = record["ackredit"]
            assert {i["id"] for i in saved["items"]} == expected
            assert len(record["uses"]) == len(expected)
            assert all(u["roles"] == ["scientific_criterion"] for u in record["uses"])
    bibtex = run.attribution.report("bibtex").lower()
    assert bibtex.count("@") == 3
    assert all(item[4:] in bibtex for item in (APC, WEIGHTS, INFO))
