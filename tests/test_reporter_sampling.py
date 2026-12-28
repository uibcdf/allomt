"""Verify coverage and finite-sample behavior against independent probability laws."""

from itertools import product
from math import comb, fsum, log2, prod
from pathlib import Path
from statistics import mean, pstdev

import pytest

import allomt


@pytest.fixture(scope="module")
def example():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
        import check_reporter_sampling

        return check_reporter_sampling


@pytest.fixture(scope="module")
def study(example):
    return example.run()


def _compare(before, after, required):
    context = allomt.ReporterPairContext(
        "target", "X", "Y", "Z", "fixed", "paired", required_driver_states=required
    )
    x = (0, 0, 1, 1)
    return allomt.compare_reporter_dependence(
        context,
        modulator="M",
        paired=True,
        test_within=False,
        max_permutations=2,
        blocks=(
            allomt.ReporterBlock(context, "pair", None, x, (0, 1, 0, 1), before, "ref"),
            allomt.ReporterBlock(context, "pair", "M", x, x, after, "treated"),
        ),
    )


def test_required_but_unseen_state_leaves_raw_comparison_and_paired_test_intact():
    same = (0,) * 4
    observed = _compare(same, same, ())
    assert observed.standardized_change_bits == 1
    declared = [7, 0]
    trapped = _compare(same, same, declared)
    declared.clear()
    assert trapped.context.required_driver_states == (0, 7)
    assert trapped.unshared_states == ()
    assert trapped.unobserved_required_states == (7,)
    assert trapped.standardized_change_bits is None
    assert trapped.reference == observed.reference
    assert trapped.treated == observed.treated
    assert trapped.conditional_change_bits == observed.conditional_change_bits == 1
    assert (
        trapped.paired_test
        == observed.paired_test
        == allomt.BlockPermutationTest("exact", 2, 2)
    )
    assert trapped.attribution == observed.attribution


def test_disjoint_missing_categories_and_nonrequired_observations():
    result = _compare((0, 0, 1, 1), (0, 0, 2, 2), (0, 1, 3, 4))
    assert result.unobserved_required_states == (3, 4)
    assert result.unshared_states == (1, 2)
    assert result.standardized_change_bits is None
    complete = _compare((0, 1, 0, 1), (0, 1, 0, 1), (0,))
    assert complete.standardized_change_bits == 1
    assert complete.unobserved_required_states == complete.unshared_states == ()
    assert [s.state for s in complete.reference.by_driver] == [0, 1]


@pytest.mark.parametrize("states", [(1, 1), (-1,), (0.0,), (True,), (None,), ([1],)])
def test_required_states_are_distinct_integer_labels(states):
    with pytest.raises(ValueError, match="required driver states"):
        _compare((0,) * 4, (0,) * 4, states)


@pytest.mark.parametrize("states", ["", "01", b"01", {0: "A"}])
def test_reject_ambiguous_driver_collections(states):
    with pytest.raises(TypeError, match="integer labels"):
        _compare((0,) * 4, (0,) * 4, states)


def test_independent_null_by_expected_entropy_and_complete_four_draw_distribution(
    study,
):
    # For each of K equiprobable categories its marginal count is Bin(n, 1/K).
    def entropy(n, k):
        return k * fsum(
            comb(n, m) * (k - 1) ** (n - m) / k**n * (m / n) * log2(n / m)
            for m in range(1, n + 1)
        )

    for n, row in study["single_state_null"].items():
        assert row["mean_bits"] == pytest.approx(
            2 * entropy(n, 2) - entropy(n, 4), abs=1e-14
        )

    def empirical(values):
        return mean(log2(len(values) / values.count(value)) for value in values)

    draws = [
        empirical(x) + empirical(y) - empirical(tuple(zip(x, y, strict=True)))
        for x in product((0, 1), repeat=4)
        for y in product((0, 1), repeat=4)
    ]
    assert study["single_state_null"][4]["sd_bits"] == pytest.approx(pstdev(draws))
    row = study["redistribution"]
    assert row["raw_mean_bits"] == pytest.approx(0.00172942477906339)
    assert row["standardized_mean_bits"] == pytest.approx(0.0410700440128174)
    assert row["standardized_sd_bits"] == pytest.approx(0.10396878036528)
    matched = study["matched_counts"]
    assert matched["standardized_mean_bits"] == matched["raw_mean_bits"] == 0
    assert matched["standardized_sd_bits"] > row["standardized_sd_bits"]


def test_coverage_matches_path_enumeration_at_fixed_effort(example, study):
    # Enumerate all short paths, including transitions back into the same state.
    for blocks, length, rho in [(1, 4, 0.9), (2, 2, 0.9), (1, 4, 1), (4, 1, 0)]:
        expected = {"complete": 0, "unobserved_required": 0, "unshared": 0}
        paths = {}
        for path in product((0, 1), repeat=blocks * length):
            paths[path] = prod(
                (7 / 8, 1 / 8)[z]
                if i % length == 0
                else rho * (z == path[i - 1]) + (1 - rho) * (7 / 8, 1 / 8)[z]
                for i, z in enumerate(path)
            )
        for left, right in product(paths, repeat=2):
            if set(left) != set(right):
                status = "unshared"
            elif len(set(left)) == 1:
                status = "unobserved_required"
            else:
                status = "complete"
            expected[status] += paths[left] * paths[right]
        result = example._coverage(blocks, length, rho)
        for name, value in expected.items():
            assert result[name] == pytest.approx(value, abs=1e-14)
    for row in study["coverage"]:
        assert row["blocks_per_arm"] * row["frames_per_block"] == 16
        assert row["complete"] + row["unshared"] + row[
            "unobserved_required"
        ] == pytest.approx(1)


def test_rejection_probabilities_from_orientation_counts(example, study):
    # In this design the absolute information difference increases with
    # |2*k-n|. Compute both binomial tails without permuting any traces.
    assert study["paired_alpha"] == 0.05
    assert [row["independent_pairs"] for row in study["paired"]] == [3, 5, 6, 8, 10]
    for row in study["paired"]:
        n = row["independent_pairs"]
        assert row["minimum_p"] == 2 / 2**n
        rejected = [
            k
            for k in range(n + 1)
            if 2 * sum(comb(n, j) for j in range(min(k, n - k) + 1)) / 2**n <= 0.05
        ]
        assert row["rejected_counts"] == rejected
        assignments = [sum(bits) for bits in product((0, 1), repeat=n)]
        assert row["false_positive"] == sum(k in rejected for k in assignments) / 2**n
        assert row["false_positive"] <= 0.05
        assert row["power_75"] == sum(3**k for k in assignments if k in rejected) / 4**n
        assert row["power_100"] == float(n in rejected)

    example_75 = example._assignment(4, 3)
    assert example_75.standardized_change_bits == pytest.approx(0.41086955972536865)
    assert example_75.marginal_change_bits == 0


def test_repeated_frames_and_spurious_replicates_are_distinct(study):
    three = study["paired"][0]
    assert study["repeated_frames"] == {**three, "frame_repeats": 2}
    assert three["false_positive"] == three["power_100"] == 0
    invalid = study["invalid_duplicated_pairs"]
    assert invalid["rejected_counts"] == [0, 3]
    assert invalid["false_positive"] == 2 / 8
    assert study["paired"][2]["false_positive"] == 2 / 64


def test_offline_summary_preserves_both_credit_branches(study):
    measured, paired = study["method_credits"]
    assert (
        measured["comparisons"] == sum(comb(n + 3, 3) for n in (4, 8, 16, 28)) + 9 * 9
    )
    assert paired["comparisons"] == sum(n + 1 for n in (3, 5, 6, 8, 10, 3, 3))
    for row in measured, paired:
        assert row["attribution"]["status"] == "offline"
    assert [r["id"] for r in measured["attribution"]["references"]] == [
        "doi:10.1002/047174882x.ch2"
    ]
    assert [r["id"] for r in paired["attribution"]["references"]] == [
        "doi:10.1002/047174882x.ch2",
        "doi:10.1016/j.neuroimage.2015.05.092",
    ]


def test_control_credits_only_the_executed_methods(example):
    ackredit = pytest.importorskip("ackredit")
    information = "doi:10.1002/047174882x.ch2"
    blocks = "doi:10.1016/j.neuroimage.2015.05.092"
    with ackredit.session("reporter sampling"), allomt.attribution():
        with ackredit.capture("analytical coverage") as run:
            example._coverage(1, 16, 1)
        assert {i["id"] for i in run.attribution.to_dict()["items"]} == {information}
        result = example._assignment(3, 1)
        assert result.attribution["status"] == "recorded"
        assert {i["id"] for i in result.attribution["ackredit"]["items"]} == {
            information,
            blocks,
        }
        assert {i["id"] for i in ackredit.get_attribution().to_dict()["items"]} == {
            information,
            blocks,
        }
