"""Averaging signed fluctuations across runs and composing the violin model."""

from dataclasses import replace

import pytest

import allomt

REF = allomt.ReceptorContext("mapped traces", "domain", (4, 5, 6, 7))
A = allomt.MotionRun(
    "short",
    2,
    (3, 1, 0),
    (
        (0.5, 0.25, 0.0),
        (0.25, 0.25, 0.0),
        (0.0, 0.0, 0.25),
    ),
    {(1, 3): 2, (0, 1): 1},
)
# Reversed atom order and reversed signed motion at a different amplitude.
B = allomt.MotionRun(
    "long",
    10,
    (0, 1, 3),
    (
        (0.25, 0.125, 0.0),
        (0.125, 0.5, -0.25),
        (0.0, -0.25, 0.25),
    ),
    {(3, 1): 5, (1, 0): 10, (3, 0): 4},
)


def motion(*runs, threshold=0.75):
    return allomt.build_motion_network(
        runs,
        reference=REF,
        min_contact_fraction=threshold,
        provenance="controlled alignments",
    )


def test_align_before_equal_run_mean_and_keep_cancelling_contact():
    result = motion(A, B)
    assert result.frame_counts == {"short": 2, "long": 10}
    assert result.contact_fractions == {(0, 1): 0.75, (1, 3): 0.75, (0, 3): 0.2}
    assert result.model.contacts == ((0, 1), (1, 3))
    assert result.model.node_atoms == A.node_atoms
    assert result.run_correlations["short"][0][1] == pytest.approx(2**-0.5)
    assert result.run_correlations["long"][0][1] == pytest.approx(-(2**-0.5))
    assert result.model.correlations[0][1] == 0
    assert result.model.correlations[2][1] == pytest.approx(2**-2.5)
    assert result.model.correlations[1][1] == 1
    assert motion(B, A).model.correlations[0][1] == result.model.correlations[2][1]
    assert motion(A, B, threshold=1).model.contacts == ()
    assert result.attribution["references"][0]["doi"] == "10.1002/prot.340110305"


def test_exact_cancellation_is_lost_support_not_separation():
    import networkx as nx

    maps = allomt.compare_violin_communities(
        {"aligned": motion(A, threshold=0.5).model, "opposed": motion(A, B).model},
        reference=REF,
        graph_backend=nx,
    )
    # Both contact graphs are the same chain. The opposed cohort loses 1--3.
    assert maps.changes("aligned", "opposed", contact_only=True).comparable_pairs == 3
    assert maps.configurations[1].against_contacts.lost_support == ((0, 3), (1, 3))
    assert maps.configurations[1].against_contacts.separated == ()
    assert "10.1002/prot.340110305" not in str(maps.attribution)


@pytest.mark.parametrize("threshold", [0, -1, 1.01, float("nan"), True])
def test_no_zero_support_or_wrong_threshold(threshold):
    with pytest.raises(ValueError):
        motion(A, threshold=threshold)


@pytest.mark.parametrize(
    "change",
    [
        dict(frames=1),
        dict(label=""),
        dict(node_atoms=(0, 1, 1)),
        dict(node_atoms=(0, 1, 2)),
        dict(contact_counts={(1, 1): 2}),
        dict(contact_counts={(0, 2): 1}),
        dict(contact_counts={(1, 3): 11}),
        dict(contact_counts={(1, 3): 1, (3, 1): 2}),
        dict(contact_counts={(1, 3): True}),
        dict(relative_covariance=((1,),)),
        dict(relative_covariance=((0, 0, 0), (0, 0.5, 0), (0, 0, 0.5))),
        dict(relative_covariance=((1, 0, 0), (0, 1, 0), (0, 0, 1))),
        dict(relative_covariance=((0.5, 0.1, 0), (0, 0.25, 0), (0, 0, 0.25))),
        dict(relative_covariance=((0.5, 0.4, 0), (0.4, 0.25, 0), (0, 0, 0.25))),
        dict(relative_covariance=((0.5, float("nan"), 0), (0, 0.25, 0), (0, 0, 0.25))),
    ],
)
def test_incomplete_or_ambiguous_observations(change):
    with pytest.raises(ValueError):
        motion(A, replace(B, **change))


def test_duplicate_or_missing_runs():
    with pytest.raises(ValueError, match="unique label"):
        motion(A, A)
    with pytest.raises(ValueError, match="at least one"):
        motion()


def test_motion_credit_is_local_and_repeatable():
    ackredit = pytest.importorskip("ackredit")
    offline = motion(A)
    with ackredit.session("motion"), allomt.attribution():
        with pytest.raises(ValueError):
            motion(A, A)
        assert not ackredit.get_attribution().to_dict()["uses"]
        results = [motion(A), motion(A)]
        bib = ackredit.get_attribution().report("bibtex")
        assert bib.count("@") == bib.count("10.1002/prot.340110305}") == 1
    for result in results:
        assert result == offline
        assert result.attribution["status"] == "recorded"
        assert result.attribution["ackredit"]["uses"][0]["roles"] == [
            "scientific_criterion"
        ]
        assert (
            result.attribution["ackredit"]["uses"][0]["item_id"]
            == "doi:10.1002/prot.340110305"
        )
