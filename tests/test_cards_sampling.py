"""Check trajectory-level CARDS inference against independent enumerations."""

from dataclasses import replace
from itertools import permutations, product
from math import comb, factorial, log2
from pathlib import Path
from statistics import mean, pstdev

import pytest

import allomt

CARDS = "doi:10.1021/acs.jctc.6b01181"
CORES = "doi:10.1021/jp0761665"
TIMES = "doi:10.1063/1.2001629"
INFO = "doi:10.1002/047174882x.ch2"
PERM = "doi:10.1016/j.neuroimage.2015.05.092"
BOOT = "doi:10.1214/aos/1176344552"


@pytest.fixture(scope="module")
def example():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
        import check_cards_sampling

        return check_cards_sampling


@pytest.fixture(scope="module")
def study(example):
    return example.run()


def assess(rows, term="dd", **options):
    return allomt.assess_cards_sampling(
        rows, term=term, **({"first": "A", "second": "B"} | options)
    )


def test_same_perfect_score_different_null_and_replicate_resolution(study):
    for n in range(1, 7):
        r = study[f"aligned {n}"]
        assert r.observed == 1 and r.pair.dd.frames == n * 128
        if n == 1:
            assert r.permutation.status == r.bootstrap.status == "single_replicate"
            assert r.permutation.p_value is r.bootstrap.std is None
            continue
        assert r.permutation.p_value == 1 / factorial(n)
        assert r.bootstrap.draws == n**n
        assert r.bootstrap.fits == comb(2 * n - 1, n)
        assert r.bootstrap.std == 0
    shared = study["common clock"]
    assert shared.pair.ss.bits == study["aligned 6"].pair.ss.bits == 0
    assert shared.observed == shared.permutation.mean == 1
    assert shared.permutation.extreme == shared.permutation.draws == 720
    assert shared.permutation.p_value == 1
    assert shared.bootstrap.std == shared.permutation.std == 0


def test_displaced_pause_matches_binary_entropy_and_binomial_bootstrap(study):
    r = study["one displaced"]
    a = (0, 8, 16, 24, 32, 40)
    b = (*a[:-1], 24)

    def score(distance):
        # Balanced labels disagree on twice the offset of the two pauses.
        q = distance / (6 * 64)
        return 1 + sum(p * log2(p) for p in (q, 1 - q) if p)

    null = [
        score(sum(abs(x - y) for x, y in zip(a, order, strict=True)))
        for order in permutations(b)
    ]
    assert r.observed == pytest.approx(score(16))
    assert r.permutation.mean == pytest.approx(mean(null))
    assert r.permutation.std == pytest.approx(pstdev(null))
    assert r.permutation.extreme == sum(x >= score(16) for x in null) == 4
    # The displaced replicate appears k times with probability Bin(6, 1/6).
    weights = [comb(6, k) * 5 ** (6 - k) / 6**6 for k in range(7)]
    mu = sum(w * score(k * 16) for k, w in enumerate(weights))
    var = sum(w * (score(k * 16) - mu) ** 2 for k, w in enumerate(weights))
    assert r.bootstrap.mean == pytest.approx(mu)
    assert r.bootstrap.std == pytest.approx(var**0.5)
    assert r.bootstrap.p_value is None


def test_ties_limit_false_positives_under_uniform_pairing(example):
    starts = (0, 8, 16, 24, 32, 40)
    # The score decreases with total displacement in this range. Check
    # the two attainable tails bracketing 5% against all null pairings.
    distances = [
        sum(abs(x - y) for x, y in zip(starts, order, strict=True))
        for order in permutations(starts)
    ]
    assert max(distances) < 6 * 64 / 2
    assert sum(sum(d <= obs for d in distances) <= 36 for obs in distances) == 24
    for paired, count in [((16, 8, 0, 24, 32, 40), 24), ((24, 8, 16, 0, 32, 40), 70)]:
        r = assess(example.controls(starts, paired), max_permutations=720)
        assert r.permutation.extreme == count
        assert r.permutation.p_value == count / 720


def test_thinning_can_remove_overlap_or_variation(study):
    for key, reason in [("stride 2", "no_overlap"), ("stride 3", "constant")]:
        r = study[key]
        assert r.permutation.status == r.bootstrap.status == reason
        assert r.permutation.p_value is r.bootstrap.std is None
        assert not r.permutation.draws and not r.bootstrap.fits
    assert study["stride 2"].observed is None
    assert study["stride 3"].observed == 0
    assert study["stride 3"].pair.dd.frames == 252
    row = study["stride 3"].replicates[0]
    assert row.frame_indices == tuple(range(0, 130, 3))
    assert row.frame_interval == allomt.ThermodynamicQuantity(3, "ps")


def _mixed(example):
    rows = example.controls((0, 8, 16), (0, 16, 32))
    steady = (0,) + (180,) * 64 + (0,) * 64 + (180,)
    last = replace(
        rows[2], dihedrals=tuple(replace(d, angles=steady) for d in rows[2].dihedrals)
    )
    return (*rows[:2], last)


@pytest.mark.parametrize(
    "term", ["structural_all", "ss", "sd", "ds", "dd", "disorder_mediated", "holistic"]
)
def test_direct_reanalysis_of_every_order_and_resample(example, term):
    rows = _mixed(example)
    r = assess(
        rows, term, likelihood_cutoff=5, max_permutations=6, max_bootstrap_fits=10
    )

    def score(segments):
        pair = allomt.analyze_cards(segments, likelihood_cutoff=5).pairs[0]
        channel = getattr(pair, term)
        return (
            channel.normalized if isinstance(channel, allomt.CardsChannel) else channel
        )

    null = [
        score(
            [
                replace(x, dihedrals=(x.dihedrals[0], y.dihedrals[1]))
                for x, y in zip(rows, order, strict=True)
            ]
        )
        for order in permutations(rows)
    ]
    draws = [
        score([replace(row, segment_id=str(i)) for i, row in enumerate(sample)])
        for sample in product(rows, repeat=3)
    ]
    assert r.observed == score(rows)
    assert r.permutation.extreme == sum(x >= r.observed - 1e-14 for x in null)
    assert r.permutation.mean == pytest.approx(mean(null))
    assert r.permutation.std == pytest.approx(pstdev(null))
    assert r.bootstrap.fits == 10 and r.bootstrap.draws == 27
    assert r.bootstrap.mean == pytest.approx(mean(draws))
    assert r.bootstrap.std == pytest.approx(pstdev(draws))
    if term == "dd":
        # At cutoff 5 every draw with fewer than two burst traces becomes
        # constant. Reusing the original dynamical labels would give 1.
        assert r.bootstrap.constant == 7
        assert assess(rows, max_bootstrap_fits=10).bootstrap.constant == 1


def _row(key, angles, centers=(0, 180)):
    return allomt.CardsTrajectory(
        "target",
        "condition",
        key,
        range(len(angles)),
        allomt.ThermodynamicQuantity(1, "ps"),
        tuple(
            allomt.CardsDihedral(name, angles, centers, 90, "degree") for name in "AB"
        ),
        "censoring control",
    )


def test_disjoint_intervals_after_exchange_withhold_tail_keep_constant_draws():
    rows = (
        _row("early", (0, 180, 180, 0, 0, 0, 0, 0)),
        _row("late", (180, 180, 180, 180, 0, 0, 180, 180)),
    )
    r = assess(rows, "ss", max_permutations=2, max_bootstrap_fits=3)
    assert r.observed == 1
    assert r.permutation.frame_range == (0, 4)
    assert r.permutation.status == "incomplete"
    assert r.permutation.draws == 2 and r.permutation.missing == 1
    assert r.permutation.p_value is r.permutation.mean is r.permutation.std is None
    assert r.bootstrap.constant == 2 and r.bootstrap.frame_range == (4, 4)
    assert r.bootstrap.mean == r.bootstrap.std == 0.5


def test_missing_draws_use_ordered_multiplicities_and_suppress_spread():
    rows = (
        _row("early", (0, 180, 180, 0, 0, 180)),
        _row("b", (0,) * 6),
        _row("c", (0,) * 6),
    )
    r = assess(rows, "ss", max_permutations=6, max_bootstrap_fits=10)
    assert r.permutation.status == r.bootstrap.status == "incomplete"
    assert r.permutation.missing == 4
    assert r.bootstrap.missing == 8
    assert r.bootstrap.frame_range == (0, 12)
    assert r.bootstrap.mean is r.bootstrap.std is None
    assert {item["id"] for item in r.attribution["references"]} == {
        CARDS,
        CORES,
        TIMES,
        INFO,
        PERM,
        BOOT,
    }


def test_structural_all_preserves_capacity_and_censored_frames():
    rows = tuple(_row(str(i), (0, 0, 120, 120), (0, 120, 240)) for i in range(2))
    r = assess(rows, "structural_all", max_permutations=2, max_bootstrap_fits=3)
    assert r.observed == pytest.approx(1 / log2(3))
    assert r.permutation.frame_range == (8, 8)
    assert r.permutation.p_value == 1 and r.bootstrap.std == 0
    assert r.pair.ss is None
    assert TIMES not in {item["id"] for item in r.attribution["references"]}


def test_selection_honors_order_and_ignores_unrelated_angles(example):
    rows = example.controls((0, 8), (24, 32))
    extra = _row("c", (90,) * 130).dihedrals[0]
    z = replace(extra, name="unrelated")
    rows = (
        replace(rows[0], dihedrals=(z, *rows[0].dihedrals)),
        replace(rows[1], dihedrals=(*rows[1].dihedrals[::-1], z)),
    )
    r = assess(iter(rows), "sd", first="B", second="A", max_permutations=2)
    other = assess(rows, "ds", max_permutations=2)
    assert (r.pair.first, r.pair.second) == ("B", "A")
    assert r.pair.sd == other.pair.ds
    assert r.permutation == other.permutation
    assert r.replicates == rows


@pytest.mark.parametrize(
    "options, message",
    [
        ({"first": "B"}, "distinct"),
        ({"second": "C"}, "present"),
        ({"first": " "}, "first dihedral"),
        ({"term": "DD"}, "CARDS term"),
        ({"likelihood_cutoff": 0}, "positive"),
        ({"max_permutations": 2.0}, "nonnegative integer"),
        ({"max_bootstrap_fits": -1}, "nonnegative integer"),
        ({"max_bootstrap_fits": True}, "nonnegative integer"),
    ],
)
def test_invalid_requests(example, options, message):
    with pytest.raises(ValueError, match=message):
        assess(example.controls((0, 8), (0, 8)), **options)


def test_replicate_identity_length_and_definition():
    a = _row("a", (0, 180, 0))
    b = _row("b", (0, 180, 0, 180))
    with pytest.raises(ValueError, match="distinct identity"):
        assess([a, a])
    with pytest.raises(ValueError, match="equal-length"):
        assess([a, b])
    with pytest.raises(ValueError, match="frame interval"):
        assess([a, replace(b, frame_interval=allomt.ThermodynamicQuantity(2, "ps"))])


def test_separate_budgets_do_not_truncate_or_force_enumeration(example):
    rows = _mixed(example)
    r = assess(rows)
    assert r.permutation.status == r.bootstrap.status == "not_requested"
    blocked = assess(rows, max_permutations=5, max_bootstrap_fits=9)
    assert r.observed == blocked.observed
    assert blocked.permutation.status == blocked.bootstrap.status == "over_budget"
    assert blocked.permutation.fits == blocked.bootstrap.fits == 0
    assert blocked.permutation.p_value is blocked.bootstrap.std is None
    assert blocked.attribution["status"] == "offline"
    assert {i["id"] for i in blocked.attribution["references"]} == {
        CARDS,
        CORES,
        TIMES,
        INFO,
    }


def test_ackredit_only_credits_the_sampling_methods_that_run(example):
    ackredit = pytest.importorskip("ackredit")
    rows = _mixed(example)
    base = {CARDS, CORES, TIMES, INFO}
    with (
        ackredit.session("sampling"),
        allomt.attribution(),
        ackredit.capture("workflow") as run,
    ):
        for p, b, extra in [
            (0, 0, set()),
            (5, 9, set()),
            (6, 9, {PERM}),
            (5, 10, {BOOT}),
            (6, 10, {PERM, BOOT}),
        ]:
            result = assess(rows, max_permutations=p, max_bootstrap_fits=b)
            record = result.attribution
            assert record["status"] == "recorded"
            assert {i["id"] for i in record["ackredit"]["items"]} == base | extra
            assert len(record["uses"]) == len(base | extra)
        empty = assess(
            [_row(i, (90, 90)) for i in "ab"], max_permutations=2, max_bootstrap_fits=3
        )
        assert {i["id"] for i in empty.attribution["ackredit"]["items"]} == {
            CARDS,
            CORES,
        }
    bibliography = run.attribution.report("bibtex").lower()
    assert bibliography.count("@") == 6
    assert all(item[4:] in bibliography for item in base | {PERM, BOOT})
    saved = ackredit.Attribution.from_dict(record["ackredit"])
    assert saved.report("bibtex").lower() == bibliography
