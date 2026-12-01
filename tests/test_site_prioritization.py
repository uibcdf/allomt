from dataclasses import replace
from types import SimpleNamespace

import pytest

from allomt import ReceptorContext, SiteScore, assess_sites, prioritize_sites


@pytest.fixture
def assessments():
    receptor = ReceptorContext("prepared-example", "A+B", tuple(range(11)))
    sites = {
        "site A": (0,),
        "site B": (1,),
        "site C": (2,),
        "different sources": (4, 5),
        "partial response": (6, 7),
    }
    score = SiteScore("ESSA mean shift", 3.5, "%", "ESSA", "control scan")

    def assess(sources, receivers, matrix, n_modes):
        response = SimpleNamespace(
            source_atoms=sources,
            receiver_atoms=receivers,
            raw=tuple((1.0,) * len(receivers) for _ in sources),
            matrix=matrix,
            normalized=True,
            n_modes=n_modes,
            total_modes=6,
            metadata={
                "source_frame": 0,
                "units": "normalized spring units",
                "node_map": {
                    "atom_index": list(range(11)),
                    "group_index": list(range(11)),
                },
            },
            attribution={"references": ["PRS"]},
        )
        return assess_sites(
            response,
            receptor=receptor,
            sites=sites,
            functional_atoms=(10, 9, 8),
            site_scores={"site A": (score,)},
        )

    return {
        "3 modes": assess(
            (0, 1, 2, 4, 5, 6, 7),
            (8, 9, 10),
            (
                (4, 2, 9),
                (1, 3, 99),
                (4, 2, 0),
                (3, 4, 1),
                (4, 3, 1),
                (2, float("nan"), 2),
                (1, 1, 1),
            ),
            3,
        ),
        "5 modes": assess(
            (7, 6, 4, 2, 1, 0),
            (9, 8),
            ((1, 1), (2, 2), (3, 3), (1, 1), (6, 4), (2, 4)),
            5,
        ),
    }


def test_priorities_compare_same_receivers_and_eligible_sites(assessments):
    result = prioritize_sites(assessments)
    first, second = result.configurations

    assert result.receiver_atoms == (8, 9)
    assert [row.site.site_id for row in first.sites[:3]] == [
        "site A",
        "site C",
        "site B",
    ]
    assert [row.mean_normalized_prs for row in first.sites[:3]] == [3.0, 3.0, 2.0]
    assert [row.rank for row in first.sites] == [1, 1, 3, None, None]
    assert [row.site.site_id for row in second.sites[:3]] == [
        "site B",
        "site A",
        "site C",
    ]
    assert [row.rank for row in second.sites] == [1, 2, 3, None, None]
    assert result.rank_ranges == {"site A": (1, 2), "site B": (1, 3), "site C": (1, 3)}
    assert result.unranked_sites == {
        "different sources": "different_source_atoms",
        "partial response": "insufficient_coverage",
    }
    assert first.sites[-1].mean_normalized_prs is None
    assert second.sites[-1].mean_normalized_prs == 1.5
    assert second.assessment is assessments["5 modes"]
    assert second.assessment.unmapped_functional_atoms == (10,)
    assert first.sites[0].site.site_atoms == (0,)
    assert first.sites[0].site.scores[0].method == "ESSA"


def test_no_common_receivers_leaves_all_sites_unranked(assessments):
    reference = assessments["3 modes"]
    restricted = replace(
        reference,
        sites=tuple(
            replace(site, receivers=(site.receivers[2],)) for site in reference.sites
        ),
    )
    result = prioritize_sites(
        {"3 modes": restricted, "5 modes": assessments["5 modes"]}
    )
    assert result.receiver_atoms == ()
    assert result.rank_ranges == {}
    assert result.unranked_sites == dict.fromkeys(
        (site.site_id for site in reference.sites), "insufficient_coverage"
    )


@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("normalized", False, "self-normalized"),
        (
            "receptor",
            ReceptorContext("other-receptor", "A", (0,)),
            "same prepared receptor",
        ),
        ("functional_atoms", (8, 9), "same functional atom selection"),
        ("sites", (), "same site IDs and atom selections"),
    ],
)
def test_incompatible_assessments_are_rejected(assessments, field, value, message):
    assessments["5 modes"] = replace(assessments["5 modes"], **{field: value})
    with pytest.raises(ValueError, match=message):
        prioritize_sites(assessments)
