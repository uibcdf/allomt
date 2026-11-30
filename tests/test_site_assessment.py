from types import SimpleNamespace

import pytest

from allomt import ReceptorContext, SiteScore, assess_sites


@pytest.fixture
def case():
    receptor = ReceptorContext("prepared-example", "A+B", (0, 0, 1, 1, 2, 3, 4, 2))
    calls = []

    def dci(*, functional_atoms):
        calls.append(functional_atoms)
        return (0.8, float("nan"), 1.2)

    response = SimpleNamespace(
        source_atoms=(2, 0, 4),
        receiver_atoms=(6, 4, 2),
        raw=((2, 8, 1), (4, 10, 24), (0, 0, 0)),
        matrix=((2, 8, 1), (2, 5, 12), (float("nan"),) * 3),
        normalized=True,
        n_modes=2,
        total_modes=3,
        metadata={
            "source_frame": 0,
            "units": "normalized spring units",
            "node_map": {
                "atom_index": [0, 2, 4, 6],
                "group_index": [0, 1, 2, 4],
                "group_id": ["10", "10", "11", "12"],
                "chain_id": ["A", "B", "B", "B"],
            },
        },
        attribution={"references": ["PRS"]},
        dci=dci,
    )
    return receptor, response, calls


def test_mapped_response_preserves_axes_coverage_and_receptor_selection(case):
    receptor, response, calls = case
    score = SiteScore("ESSA pocket mean shift", -0.5, "%", "ESSA", "saved test scan")
    result = assess_sites(
        response,
        receptor=receptor,
        sites={"candidate": (3, 7, 5), "unsupported": (5,)},
        functional_atoms=(2, 7, 6, 5),
        dci_baseline_sources=(0, 4, 2),
        site_scores={"candidate": (score,)},
    )
    candidate, unsupported = result.sites
    assert candidate.site_atoms == (3, 7, 5)
    assert candidate.scores == (score,)
    assert candidate.source_atoms == (2, 4)
    assert candidate.unmapped_site_atoms == (5,)
    assert candidate.overlapping_atoms == (7, 5)
    assert candidate.overlapping_groups == (1, 2, 3)
    assert result.unmapped_functional_atoms == (5,)
    assert result.dci_baseline_sources == (2, 0, 4)
    assert calls == [(2, 4)]

    first, second, third = candidate.receivers
    assert (first.atom_index, second.atom_index, third.atom_index) == (6, 4, 2)
    assert first.mean_raw_prs == 1.0
    assert first.mean_normalized_prs == 2.0
    assert first.off_diagonal_pairs == 2
    assert first.finite_normalized_pairs == 1
    assert first.dci == 0.8
    assert second.mean_raw_prs == 8.0
    assert second.off_diagonal_pairs == 1
    assert second.dci is None
    assert third.mean_raw_prs == 0.0
    assert third.mean_normalized_prs is None
    assert all(item.mean_raw_prs is None for item in unsupported.receivers)
    response.metadata["node_map"]["chain_id"][1] = "X"
    assert result.model_metadata["node_map"]["chain_id"][1] == "B"


def test_same_atom_pair_and_unmapped_receiver_are_explicit(case):
    receptor, response, calls = case
    result = assess_sites(
        response,
        receptor=receptor,
        sites={"overlap": (2,)},
        functional_atoms=(2, 5),
    )
    (receiver,) = result.sites[0].receivers
    assert receiver.off_diagonal_pairs == 0
    assert receiver.mean_raw_prs is None
    assert receiver.dci is None
    assert result.unmapped_functional_atoms == (5,)
    assert calls == []


def test_mismatched_model_map_and_baseline_are_rejected(case):
    receptor, response, _ = case
    options = dict(receptor=receptor, sites={"candidate": (3,)}, functional_atoms=(6,))
    with pytest.raises(ValueError, match="DCI baseline"):
        assess_sites(response, **options, dci_baseline_sources=(0, 2))
    response.metadata["node_map"]["group_index"][1] = 0
    with pytest.raises(ValueError, match="node map"):
        assess_sites(response, **options)


def test_atoms_without_group_assignments_use_exact_indices(case):
    _, response, _ = case
    receptor = ReceptorContext(
        "prepared-example", "A+B", (0, 0, 1, 1, 2, None, float("nan"), 2)
    )
    response.metadata["node_map"]["group_index"][-1] = None
    result = assess_sites(
        response,
        receptor=receptor,
        sites={"ungrouped site": (5,)},
        functional_atoms=(5, 6),
    )
    (receiver,) = result.sites[0].receivers
    assert receiver.atom_index == 6
    assert receiver.group_index is None
    assert result.unmapped_functional_atoms == (5,)
    assert result.sites[0].unmapped_site_atoms == (5,)
