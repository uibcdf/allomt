"""Analytical distributions, restricted permutation groups and method credit."""

from collections import Counter
from dataclasses import replace
from itertools import product
from math import fsum, log2
from pathlib import Path

import pytest

import allomt
from allomt import ReporterBlock, ReporterPairContext, compare_reporter_dependence

CONTEXT = ReporterPairContext("target", "X", "Y", "Z", "fixed", "one label per frame")
INFORMATION = "doi:10.1002/047174882x.ch2"
PERMUTATION = "doi:10.1016/j.neuroimage.2015.05.092"


def block(triples, key="a", modulator=None):
    x, y, z = zip(*triples, strict=True)
    return ReporterBlock(CONTEXT, key, modulator, x, y, z, "analytical control")


def compare(*blocks, **kwargs):
    return compare_reporter_dependence(
        CONTEXT, modulator="M", blocks=iter(blocks), **kwargs
    )


@pytest.fixture
def controls(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import compare_reporter_dependence as example

    return example.run()


def test_controls_separate_shared_motion_cancellation_and_composition(controls):
    shared = controls["shared motion"]
    assert shared.reference.marginal_bits == shared.treated.marginal_bits == 1
    assert shared.reference.conditional_bits == 0
    assert shared.treated.conditional_bits == 1
    reversal = controls["reversal"]
    assert reversal.reference.marginal_bits == reversal.treated.marginal_bits == 0
    assert reversal.conditional_change_bits == reversal.standardized_change_bits == 1
    assert reversal.treated.frames == 96
    assert reversal.treated.by_driver == (
        allomt.StateInformation(0, 48, 1),
        allomt.StateInformation(1, 48, 1),
    )
    mixture = controls["redistribution"]
    assert mixture.reference.conditional_bits == 0.25
    assert mixture.treated.conditional_bits == 0.75
    assert mixture.conditional_change_bits == 0.5
    assert mixture.standardized_change_bits == 0
    missing = controls["missing support"]
    assert missing.conditional_change_bits == 1
    assert missing.unshared_states == (0, 1)
    assert missing.standardized_change_bits is None


def test_known_exact_tails_clip_separately_and_preserve_pairs(controls):
    result = controls["reversal"]
    assert result.reference.conditional_test == allomt.BlockPermutationTest(
        "exact", 720, 720
    )
    assert result.treated.conditional_test == allomt.BlockPermutationTest(
        "exact", 720, 2
    )
    assert result.paired_test == allomt.BlockPermutationTest("exact", 64, 2)
    assert result.paired_test.p_value == 1 / 32
    before = result.blocks[::2]
    after = result.blocks[1::2]
    # Match by identity even with the second arm reversed and frames thinned.
    thinned = [
        replace(b, first=b.first[::2], second=b.second[::2], driver=b.driver[::2])
        for b in (*before, *reversed(after))
    ]
    reduced = compare_reporter_dependence(
        result.context, modulator="M", blocks=thinned, paired=True, max_permutations=64
    )
    assert reduced.paired_test == result.paired_test
    assert reduced.treated.conditional_bits == 1
    assert reduced.treated.conditional_test.status == "over_budget"
    assert reduced.treated.conditional_test.p_value is None
    tiny = compare_reporter_dependence(
        result.context,
        modulator="M",
        blocks=result.blocks,
        paired=True,
        max_permutations=63,
    )
    assert tiny.paired_test == allomt.BlockPermutationTest("over_budget")
    assert tiny.paired_test.p_value is None


def test_exact_trajectory_matching_and_multiple_groups_with_equal_occupancy():
    a = block([(0, 0, 0), (1, 1, 1)])
    b = replace(a, block_id="b", driver=(1, 0))
    other = replace(a, modulator="M")
    result = compare(a, b, other, max_permutations=12)
    assert result.reference.conditional_test.status == "no_exchanges"
    assert result.treated.conditional_test.p_value is None
    assert result.paired_test.status == "not_requested"
    # Two different Z traces have the same counts. There are 2! * 3! assignments.
    rows = (
        a,
        b,
        replace(a, block_id="c"),
        replace(b, block_id="d"),
        replace(b, block_id="e"),
    )
    accepted = compare(*rows, other, max_permutations=12)
    assert accepted.reference.conditional_test == allomt.BlockPermutationTest(
        "exact", 12, 12
    )
    assert (
        compare(*rows, other, max_permutations=11).reference.conditional_test.status
        == "over_budget"
    )


def test_restricted_tails_with_two_traces_and_nonbinary_labels():
    # Independently enumerated from entropies of joint and marginal tables.
    # Two pairs follow the first trace and three follow its reverse.
    cases = (
        ("59595255", "29092221", "95995999", "15205102"),
        ("95229992", "92220092", "25259255", "12220201"),
        ("99922925", "22220120", "22559992", "12011190"),
        ("25952599", "21952199", "52255529", "00121521"),
        ("92995222", "22921111", "52529525", "52509022"),
    )
    before, after = [], []
    for i, (x, y, u, v) in enumerate(cases):
        z = (0,) * 4 + (1,) * 4 if i < 2 else (1,) * 4 + (0,) * 4
        before.append(block(zip(map(int, x), map(int, y), z, strict=True), str(i)))
        after.append(block(zip(map(int, u), map(int, v), z, strict=True), str(i), "M"))
    result = compare(*before, *reversed(after), paired=True, max_permutations=32)
    assert result.reference.conditional_test == allomt.BlockPermutationTest(
        "exact", 12, 2
    )
    assert result.treated.conditional_test == allomt.BlockPermutationTest(
        "exact", 12, 3
    )
    assert result.paired_test == allomt.BlockPermutationTest("exact", 32, 12)
    paired_only = compare(
        *after, *before, paired=True, test_within=False, max_permutations=32
    )
    assert paired_only.paired_test == result.paired_test
    assert paired_only.reference.conditional_test.status == "not_requested"
    assert paired_only.treated.conditional_test.status == "not_requested"


def test_standardization_gives_conditions_equal_influence_even_with_unequal_lengths():
    pairs = list(product(range(2), repeat=2))
    a = block([(x, y, z) for z in (0, 0, 0, 1) for x, y in pairs])
    b = block(
        [(x, x if z == 0 else y, z) for z in (0, 1) for x, y in pairs], modulator="M"
    )
    result = compare(a, b)
    assert result.unshared_states == ()
    assert result.conditional_change_bits == 1 / 2
    assert result.standardized_change_bits == (3 / 4 + 1 / 2) / 2
    reverse = compare(replace(a, modulator="M"), replace(b, modulator=None))
    assert reverse.standardized_change_bits == -result.standardized_change_bits
    assert reverse.marginal_change_bits == -result.marginal_change_bits
    assert reverse.conditional_change_bits == -result.conditional_change_bits
    partial = compare(a, replace(b, driver=(0,) * 8))
    assert partial.unshared_states == (1,)
    assert partial.standardized_change_bits is None


def test_information_agrees_with_entropy_identities_for_every_binary_support():
    def entropy(rows, columns):
        counts = Counter(tuple(row[i] for i in columns) for row in rows)
        return fsum(n * log2(len(rows) / n) for n in counts.values()) / len(rows)

    grid = list(product((0, 1), repeat=3))
    for mask in range(1, 1 << len(grid)):
        rows = [cell for i, cell in enumerate(grid) if mask & (1 << i)]
        a = block(rows)
        b = block([(8 + y, 42 - x, 7 * z) for x, y, z in rows], modulator="M")
        result = compare(a, b)
        expected = entropy(rows, [0]) + entropy(rows, [1]) - entropy(rows, [0, 1])
        conditional = (
            entropy(rows, [0, 2])
            + entropy(rows, [1, 2])
            - entropy(rows, [2])
            - entropy(rows, [0, 1, 2])
        )
        assert result.reference.marginal_bits == pytest.approx(expected)
        assert result.reference.conditional_bits == pytest.approx(conditional)
        assert result.marginal_change_bits == pytest.approx(0)
        assert result.conditional_change_bits == pytest.approx(0)


def test_nonconstant_reporters_independent_inside_each_state():
    # Each reporter matches Z in three out of four draws with independent noise.
    rows = [
        (z ^ (i == 0), z ^ (j == 0), z)
        for z, i, j in product(range(2), range(4), range(4))
    ]
    a = block(rows)
    result = compare(a, replace(a, modulator="M"), paired=True)
    assert result.reference.marginal_bits > 0
    assert result.reference.conditional_bits == 0
    assert result.conditional_change_bits == result.standardized_change_bits == 0
    assert (
        result.paired_test.status
        == result.reference.conditional_test.status
        == "not_requested"
    )


@pytest.mark.parametrize("bad", [(), (-1,), (0.0,), (True,), (None,), ("A",)])
def test_invalid_labels(bad):
    with pytest.raises(ValueError, match="integer labels"):
        replace(block([(0, 0, 0)]), second=bad)


@pytest.mark.parametrize("bad", [True, -1, 0.5, None])
def test_invalid_budget(bad):
    with pytest.raises(ValueError, match="max_permutations"):
        compare(max_permutations=bad)


def test_observation_integrity_and_frozen_input():
    a = block([(1, 1, 1)])
    labels = [0]
    b = replace(a, first=labels, modulator="M")
    labels[0] = 1
    assert b.first == (0,)
    with pytest.raises(ValueError, match="distinct"):
        replace(CONTEXT, driver="X")
    with pytest.raises(ValueError, match="provenance"):
        replace(a, provenance=" ")
    with pytest.raises(ValueError, match="frame axis"):
        replace(a, driver=(0, 0))
    with pytest.raises(TypeError, match="time order"):
        replace(a, driver={1})
    with pytest.raises(ValueError, match="declared"):
        compare(a, replace(b, modulator="N"))
    with pytest.raises(ValueError, match="definitions"):
        compare(a, replace(b, context=replace(CONTEXT, sampling="other")))
    with pytest.raises(ValueError, match="duplicate"):
        compare(a, a, b)
    with pytest.raises(ValueError, match="per condition"):
        compare(b)
    with pytest.raises(ValueError, match="identity and length"):
        compare(a, replace(b, block_id="other"), paired=True)
    with pytest.raises(ValueError, match="identity and length"):
        compare(a, block([(1, 1, 1)] * 2, modulator="M"), paired=True)
    with pytest.raises(TypeError, match="paired"):
        compare(a, b, paired=1)
    with pytest.raises(TypeError, match="test_within"):
        compare(a, b, test_within=1)
    with pytest.raises(TypeError, match="ReporterBlock"):
        compare(a, b, object())


def test_only_completed_permutations_receive_method_credit():
    ackredit = pytest.importorskip("ackredit")
    a = block([(0, 0, 0)])
    b = replace(a, modulator="M")
    offline = compare(a, b)
    assert offline.attribution["status"] == "offline"
    assert [r["id"] for r in offline.attribution["references"]] == [INFORMATION]
    with ackredit.session("analysis"), allomt.attribution():
        for budget in (0, 1, 2):
            result = compare(a, b, max_permutations=budget, paired=True)
            items = result.attribution["ackredit"]["items"]
            expected = {INFORMATION, PERMUTATION} if budget == 2 else {INFORMATION}
            assert {item["id"] for item in items} == expected
        within = compare(a, replace(a, block_id="b"), b, max_permutations=2)
        assert within.paired_test.status == "not_requested"
        assert {item["id"] for item in within.attribution["ackredit"]["items"]} == {
            INFORMATION,
            PERMUTATION,
        }
        bibtex = ackredit.get_attribution().report("bibtex")
        assert "Multi-level block permutation" in bibtex
        assert "Mutual Information" in bibtex
