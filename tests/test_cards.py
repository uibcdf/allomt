"""Scientific checks for native CARDS, including censoring and source identity."""

import os
from dataclasses import replace
from itertools import pairwise
from math import exp, log2
from pathlib import Path
from statistics import mean

import pytest

import allomt
from allomt import CardsDihedral, CardsTrajectory, ThermodynamicQuantity, analyze_cards

CARDS = "doi:10.1021/acs.jctc.6b01181"
CORES = "doi:10.1021/jp0761665"
TIMES = "doi:10.1063/1.2001629"
INFO = "doi:10.1002/047174882x.ch2"


def trace(name, angles, centers=(0, 180)):
    return CardsDihedral(name, angles, centers, 90, "degree")


def segment(x, y=None, *, key="a", frames=None):
    if y is None:
        y = x
    return CardsTrajectory(
        "model",
        "reference",
        key,
        range(len(x)) if frames is None else frames,
        ThermodynamicQuantity(2, "ps"),
        (trace("x", x), trace("y", y)),
        "control",
    )


@pytest.fixture
def example(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "examples"))
    import compare_cards

    return compare_cards


def test_periodic_buffer_first_hit_and_original_frame_identity():
    angles = [90, 45, 46, 134, 315, 100, 135, 260, -180, 361, 330]
    frames = tuple(range(10, 10 + 3 * len(angles), 3))
    row = segment(angles, frames=frames)
    angles.clear()
    result = analyze_cards([row])
    dynamics = result.dynamics[0]
    assigned = dynamics.assignments[0]
    assert assigned.rotamers == (None, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0)
    assert assigned.transition_frames == (28, 37)
    assert dynamics.persistence_steps == mean([5, 4, 3, 2, 1, 3, 2, 1])
    assert dynamics.exchange_steps == 3
    assert assigned.disorder == (None,) * 6 + (0,) * 3 + (None,) * 2
    pair = result.pairs[0]
    assert pair.structural_all.frames == 10 and pair.structural_all.both_vary
    assert pair.ss.frames == 3 and not pair.ss.both_vary


def test_no_cross_segment_transitions_or_buffer_memory():
    one = segment([0, 0, 180, 180])
    two = segment([90, 0, 0, 180], key="b")
    result = analyze_cards([one, two])
    d = result.dynamics[0]
    assert d.assignments[1].rotamers[0] is None
    assert d.complete_intervals == 0
    assert d.exchange_steps is d.separable is None
    assert d.persistence_steps == 1.5
    assert result.pairs[0].ss is result.pairs[0].holistic is None
    assert result.pairs[0].structural_all.frames == 7


def test_disjoint_dynamic_intervals_cannot_be_combined():
    result = analyze_cards([segment([0, 180, 0, 0, 0, 0], [0, 0, 0, 180, 180, 0])])
    assert all(d.complete_intervals == 1 for d in result.dynamics)
    pair = result.pairs[0]
    assert pair.structural_all.frames == 6
    assert pair.dd is pair.disorder_mediated is pair.holistic is None


def test_declared_channel_capacity_survives_an_unvisited_rotamer():
    angles = [0, 120, 0, 120, 0, 120]
    row = segment(angles)
    left, right = (trace(name, angles, (0, 120, 240)) for name in ("x", "y"))
    p = analyze_cards([replace(row, dihedrals=(left, right))]).pairs[0]
    assert p.ss.observed_states == (2, 2)
    assert p.ss.bits == 1
    assert p.ss.normalized == pytest.approx(1 / log2(3))
    assert p.dd.capacity_bits == p.sd.capacity_bits == p.ds.capacity_bits == 1
    mixed = replace(row, dihedrals=(left, trace("y", [0, 180, 0, 180, 0, 180])))
    assert analyze_cards([mixed]).pairs[0].ss.normalized == 1


def test_exact_controls_and_orientation(example):
    results = example.controls()
    expected = {
        "offset bursts": (0, 0, 0, 0),
        "synchronous bursts": (0, 0, 0, 1),
        "structure only": (1, 0, 0, 0),
        "structure vs disorder": (0, 1, 0, 0),
        "disorder vs structure": (0, 0, 1, 0),
    }
    for name, values in expected.items():
        result = results[name]
        p = result.pairs[0]
        terms = (p.ss, p.sd, p.ds, p.dd)
        assert tuple(c.normalized for c in terms) == values
        assert {c.frames for c in terms} == {128 * len(result.trajectories)}
        assert p.disorder_mediated == sum(values[1:])
        assert p.holistic == sum(values)
    off, sync = (results[s] for s in ("offset bursts", "synchronous bursts"))
    assert off.pairs[0].dd.both_vary and sync.pairs[0].dd.both_vary
    assert off.pairs[0].structural_all.bits == sync.pairs[0].structural_all.bits == 0
    for result in (off, sync):
        for d in result.dynamics:
            assert d.complete_intervals == 4 * 65
            for a in d.assignments:
                assert a.disorder.count(0) == a.disorder.count(1) == 64
                assert a.disorder.count(None) == 2


def test_exponential_density_ratio_and_separation_are_distinct(example):
    s = example.controls()["synchronous bursts"].trajectories[0]
    d = analyze_cards([s]).dynamics[0]
    a = d.assignments[0]
    # Direct enumeration of the next observed change, without the sum formula.
    times = a.transition_frames
    waits = [next(t for t in times if t > i) - i for i in range(times[-1])]
    ord_time = mean(waits)
    dis_time = mean(end - start for start, end in pairwise(times))
    assert d.persistence_steps == ord_time
    assert d.exchange_steps == dis_time
    assert d.separable
    for start, end in pairwise(times):
        t = end - start
        ratio = (exp(-t / dis_time) / dis_time) / (exp(-t / ord_time) / ord_time)
        assert a.disorder[start:end] == (int(ratio > 3),) * t
    strict = analyze_cards([s], likelihood_cutoff=20)
    assert strict.dynamics[0].separable
    assert not strict.pairs[0].dd.both_vary
    regular = segment([0, 180] * 10)
    flat = analyze_cards([regular], likelihood_cutoff=0.1).dynamics[0]
    assert not flat.separable
    assert set(flat.assignments[0].disorder) == {0, None}


def test_pooling_respects_segment_order_and_matches_by_name():
    short = segment([0, 180, 0, 180])
    long = segment(
        [0] * 30 + [180] * 4 + [0], [180] * 28 + [0] * 2 + [180] * 5, key="b"
    )
    swapped = replace(long, dihedrals=long.dihedrals[::-1])
    one = analyze_cards([short, long])
    two = analyze_cards([short, swapped])
    assert one.pairs == two.pairs and one.dynamics == two.dynamics
    assert one.pairs == analyze_cards([long, short]).pairs
    d = one.dynamics[0]
    assert d.complete_intervals == 3
    assert d.exchange_steps == (1 + 1 + 4) / 3
    assert d.persistence_steps == (3 + 465 + 10) / 37
    assert d.assignments[0].transition_frames == (1, 2, 3)
    assert d.assignments[1].transition_frames == (30, 34)


def test_threefold_boundary_allows_classification_but_does_not_force_disorder():
    s = segment([0] * 8 + [180, 0, 180, 0, 180, 0, 180])
    d = analyze_cards([s]).dynamics[0]
    assert d.separable and d.persistence_steps == 3 * d.exchange_steps == 3
    assert d.assignments[0].disorder.count(1) == 0
    assert (
        analyze_cards([s], likelihood_cutoff=1.5)
        .dynamics[0]
        .assignments[0]
        .disorder.count(1)
        == 6
    )


def test_repeated_quartet_and_reverse_are_the_same_torsion():
    s = segment([0, 180, 0])
    x, y = s.dihedrals
    for atoms in [(0, 1, 2, 3), (3, 2, 1, 0)]:
        with pytest.raises(ValueError, match="quartet"):
            replace(
                s,
                dihedrals=(
                    replace(x, atom_indices=(0, 1, 2, 3)),
                    replace(y, atom_indices=atoms),
                ),
            )


def test_recording_follows_available_terms():
    ackredit = pytest.importorskip("ackredit")
    empty = segment([90] * 4)
    flat = segment([0] * 4)
    changing = segment([0, 180, 0, 180])
    assert analyze_cards([empty]).attribution["status"] == "offline"
    with ackredit.session("CARDS"), allomt.attribution():
        for row, extra in [(empty, set()), (flat, {INFO}), (changing, {INFO, TIMES})]:
            result = analyze_cards([row])
            record = result.attribution
            assert record["status"] == "recorded"
            assert {item["id"] for item in record["ackredit"]["items"]} == {
                CARDS,
                CORES,
            } | extra
        assert len(ackredit.get_attribution().to_dict()["items"]) == 4
        assert "10.1021/acs.jctc.6b01181" in ackredit.get_attribution().report("bibtex")


@pytest.mark.parametrize(
    "change",
    [
        {"unit": "radian"},
        {"angles": (0, float("nan"))},
        {"centers": (0, 360)},
        {"centers": (350, 10)},
        {"core_width": 0},
        {"core_width": 180},
        {"core_width": True},
        {"atom_indices": (0, 1, 2, 2)},
        {"angles": {0, 1}},
    ],
)
def test_bad_dihedral(change):
    with pytest.raises((ValueError, TypeError)):
        replace(trace("x", [0, 180]), **change)


def test_reject_mismatches():
    s = segment([0, 180, 0])
    with pytest.raises(ValueError, match="uniformly"):
        replace(s, frame_indices=(0, 1, 3))
    with pytest.raises(ValueError, match="match"):
        replace(s, frame_indices=(0, 1))
    with pytest.raises(ValueError, match="distinct identity"):
        analyze_cards([s, s])
    with pytest.raises(ValueError, match="ps"):
        replace(s, frame_interval=ThermodynamicQuantity(2, "fs"))
    for change in (
        {"target": "different"},
        {"condition": "treated"},
        {"frame_interval": ThermodynamicQuantity(1, "ps")},
    ):
        with pytest.raises(ValueError, match="condition"):
            analyze_cards([s, replace(s, segment_id="b", **change)])
    for change in (
        {"name": "another"},
        {"centers": (180, 0)},
        {"atom_indices": (1, 2, 3, 4)},
    ):
        traces = (replace(s.dihedrals[0], **change), s.dihedrals[1])
        with pytest.raises(ValueError, match="segments must share"):
            analyze_cards([s, replace(s, segment_id="b", dihedrals=traces)])
    with pytest.raises(ValueError, match="cutoff"):
        analyze_cards([s], likelihood_cutoff=0)


def test_pentalanine_identity_units_geometry_and_support(example):
    source = os.environ.get("ALLOMT_PENTALANINE_H5")
    if not source:
        pytest.skip("Set ALLOMT_PENTALANINE_H5 to the pinned MolSysMT trajectory")
    import mdtraj as md
    import numpy as np
    import pyunitwizard as puw

    path = Path(source)
    with puw.context(standard_units=["nm", "fs", "degrees"]):
        alternate = example.peptide_segment(path)
    with puw.context(standard_units=["nm", "ps", "radians"]):
        results = dict(example.replay(path))
    segment = results[90].trajectories[0]
    independent = md.load(str(path))
    assert segment.frame_indices == alternate.frame_indices == tuple(range(5000))
    assert (
        segment.frame_interval
        == alternate.frame_interval
        == ThermodynamicQuantity(10, "ps")
    )
    np.testing.assert_array_equal(independent.time, np.arange(10, 50001, 10))
    geometry = {}
    for kind, function in (("phi", md.compute_phi), ("psi", md.compute_psi)):
        indices, radians = function(independent, periodic=False)
        for i, atoms in enumerate(indices):
            geometry[f"{kind}-{i + 1}"] = (
                tuple(atoms),
                np.rad2deg(radians[:, i].astype(float)),
            )
    for a, b in zip(segment.dihedrals, alternate.dihedrals, strict=True):
        atoms, expected = geometry[a.name]
        assert a.atom_indices == b.atom_indices == atoms
        np.testing.assert_allclose(a.angles, b.angles, rtol=0, atol=1e-10)
        circular_error = (np.asarray(a.angles) - expected + 180) % 360 - 180
        assert np.max(np.abs(circular_error)) < 0.001
    for width, count, varying in [(90, 45, 45), (60, 43, 34)]:
        pairs = results[width].pairs
        assert len(pairs) == 45
        assert sum(p.holistic is not None for p in pairs) == count
        assert sum(p.ss is not None and p.ss.both_vary for p in pairs) == varying
        assert not any(p.dd is not None and p.dd.both_vary for p in pairs)
        sampling = allomt.assess_cards_sampling(
            results[width].trajectories,
            first=pairs[0].first,
            second=pairs[0].second,
            term="ss",
            max_permutations=720,
            max_bootstrap_fits=462,
        )
        assert sampling.pair == pairs[0]
        assert (
            sampling.permutation.status
            == sampling.bootstrap.status
            == "single_replicate"
        )
        assert sampling.permutation.p_value is sampling.bootstrap.std is None
