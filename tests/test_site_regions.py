from types import SimpleNamespace

import pytest

from allomt import ReceptorContext, SiteScore, compare_site_regions


@pytest.fixture
def inputs():
    receptor = ReceptorContext("analytic control", "A", (0, 1, 2, 3, 3, 4, 5))

    def response(receivers, matrix, modes):
        return SimpleNamespace(
            source_atoms=(0, 1, 2),
            receiver_atoms=receivers,
            raw=((1, 1, 1),) * 3,
            matrix=matrix,
            normalized=True,
            n_modes=modes,
            total_modes=5,
            metadata={
                "source_frame": 0,
                "units": "normalized spring units",
                "node_map": {
                    "atom_index": [0, 1, 2, 3, 5, 6],
                    "group_index": [0, 1, 2, 3, 4, 5],
                },
            },
            attribution={"references": ["PRS"]},
        )

    responses = {
        "short window": response(
            (3, 5, 6), ((8, 7, 9), (6, 2, 1), (7, float("nan"), 2)), 2
        ),
        "long window": response((6, 3, 5), ((8, 9, 5), (3, 5, 2), (4, 8, 2)), 5),
    }
    options = dict(
        receptor=receptor,
        sites={
            "broad response": (0,),
            "preferential response": (1,),
            "partial response": (2,),
        },
        functional_atoms=(3,),
        control_regions={"control A": (5,), "control B": (6,)},
    )
    return responses, options


def test_compare_site_regions_exposes_priority_change_and_missing_evidence(inputs):
    responses, options = inputs
    score = SiteScore("ESSA mean shift", 4.5, "%", "ESSA", "control data")
    options["site_scores"] = {"preferential response": iter((score,))}
    options["sites"]["preferential response"] = iter((1,))
    comparison = compare_site_regions(responses, **options)
    preferential, broad, partial = comparison.sites

    assert [
        entry.site.site_id for entry in comparison.functional.configurations[0].sites
    ] == ["broad response", "partial response", "preferential response"]
    assert preferential.site_id == "preferential response"
    assert preferential.site_atoms == (1,)
    assert preferential.contrast_range == (2.0, 5.0)
    assert preferential.contrasts[0].functional_response == 6.0
    assert preferential.contrasts[0].control_responses == {
        "control A": 2.0,
        "control B": 1.0,
    }
    assert preferential.contrasts[0].differences == {"control A": 4.0, "control B": 5.0}
    assert broad.site_id == "broad response"
    assert broad.contrast_range == (-1.0, 4.0)
    assert partial.contrast_range is None
    assert partial.contrasts[0].differences == {"control A": None, "control B": 5.0}
    assert partial.contrasts[1].differences == {"control A": 6.0, "control B": 4.0}
    (preferred_site,) = [
        site
        for site in comparison.controls["control A"].configurations[1].assessment.sites
        if site.site_id == preferential.site_id
    ]
    assert preferred_site.scores == (score,)


@pytest.mark.parametrize("control_atoms", [(3,), (4,)])
def test_compare_site_regions_rejects_functional_overlap_after_projection(
    inputs, control_atoms
):
    responses, options = inputs
    options["control_regions"] = {"overlap": control_atoms}
    with pytest.raises(ValueError, match="overlaps the functional region"):
        compare_site_regions(responses, **options)
