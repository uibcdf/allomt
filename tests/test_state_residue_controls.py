from dataclasses import replace
from types import SimpleNamespace

import pytest

from allomt import (
    CommunicationModel,
    FunctionalDistances,
    ReceptorContext,
    ResidueIdentity,
    StateDesignObjective,
    StateResponses,
    assess_sites,
    capture_site_features,
    explain_state_design_site,
    map_mutation_hypothesis,
    prioritize_residue_matched_state_sites,
    prioritize_state_design_sites,
)


def _prs(receptor, sources, receiver, values, label):
    return SimpleNamespace(
        source_atoms=sources,
        receiver_atoms=(receiver,),
        raw=((1.0,),) * len(sources),
        matrix=tuple((value,) for value in values),
        normalized=True,
        n_modes=5,
        total_modes=10,
        attribution={},
        metadata={
            "type": "analytic",
            "boundary": "isolated",
            "cutoff": label,
            "spring": 1,
            "source_frame": receptor.structure_index,
            "units": "arbitrary force units",
            "node_map": {
                "atom_index": tuple(range(len(receptor.atom_groups))),
                "group_index": receptor.atom_groups,
            },
        },
    )


@pytest.fixture
def control_pair():
    preferred = ReceptorContext("preferred", "A", (*range(8), 0))
    member = ReceptorContext("member", "A", tuple(range(10, 19)), structure_index=1)
    atom_map = {atom: 8 - atom for atom in range(8)}
    sources = tuple(range(6))
    member_sources = tuple(atom_map[atom] for atom in sources)
    receiver = 6
    member_receiver = atom_map[receiver]
    member_values = (2, 4, 99, 0, 1, 2)
    return {
        "states": {
            "preferred": StateResponses(
                preferred,
                {
                    "base": _prs(
                        preferred, sources, receiver, (6, 5, 100, 101, 9, 12), "base"
                    ),
                    "wide": _prs(
                        preferred, sources, receiver, (5, 6, 102, 98, 9, 12), "wide"
                    ),
                },
            ),
            "member": StateResponses(
                member,
                {
                    label: _prs(
                        member,
                        member_sources[::-1],
                        member_receiver,
                        member_values[::-1],
                        label,
                    )
                    for label in ("wide", "base", "extra")
                },
                atom_map,
            ),
        },
        "preferred_state": "preferred",
        "sites": {
            "candidate": (0, 8),
            "partial": (0, 7),
            "isolated": (4,),
            "functional": (6,),
            "unmodeled": (7,),
        },
        "functional_atoms": (receiver,),
        "geometry": {
            "preferred": FunctionalDistances(
                preferred,
                sources,
                (receiver,),
                ((2.0,), (2.1,), (2.2,), (1.9,), (2.0,), (6.0,)),
                "analytic preferred distances",
            ),
            "member": FunctionalDistances(
                member,
                member_sources,
                (member_receiver,),
                ((3.0,), (3.1,), (3.2,), (2.9,), (4.0,), (6.0,)),
                "analytic member distances",
            ),
        },
        "distance_tolerance": 0.4,
        "get_value": lambda value, *, to_unit: value,
        "minimum_site_group_coverage": 0.5,
    }


def test_state_residue_controls_use_shared_geometry_and_paired_medians(control_pair):
    result = prioritize_residue_matched_state_sites(**control_pair)
    candidate, partial, isolated, functional, unmodeled = result.sites

    assert result.functional_receivers == {"preferred": (6,), "member": (2,)}
    assert result.nearest_distances_nm["member"][4] == 4.0
    assert result.common_configurations == ("base", "wide")
    assert result.missing_configurations == {"preferred": ("extra",), "member": ()}
    assert candidate.preferred_atoms == (0, 8)
    assert candidate.projection.state_sources == {"preferred": (0,), "member": (8,)}
    assert candidate.control_sets == {0: (1, 2, 3)}
    assert candidate.score == partial.score == 0
    assert partial.projection.coverage == 0.5
    assert result.ranks == {
        "candidate": 1,
        "partial": 1,
        "isolated": None,
        "functional": None,
        "unmodeled": None,
    }
    first, second = candidate.contrasts
    assert (first.site_change, first.control_change, first.excess_change) == (4, 1, 3)
    assert (second.site_change, second.control_change, second.excess_change) == (
        3,
        3,
        0,
    )
    assert isolated.status == "insufficient_controls"
    assert functional.status == "overlaps_functional_region"
    assert unmodeled.status == "insufficient_shared_site_groups"


def test_state_residue_controls_retain_matched_controls_with_missing_prs(control_pair):
    response = control_pair["states"]["member"].responses["base"]
    matrix = list(response.matrix)
    matrix[response.source_atoms.index(7)] = (float("nan"),)
    response.matrix = tuple(matrix)

    candidate = prioritize_residue_matched_state_sites(**control_pair).sites[0]
    assert candidate.status == "insufficient_prs_coverage"
    assert candidate.control_sets == {0: (1, 2, 3)}
    assert candidate.score is None


def test_state_residue_controls_reuse_the_intersection_with_multiple_alternatives(
    control_pair,
):
    member = control_pair["states"]["member"]
    third = replace(member.receptor, source_id="third")
    control_pair["states"]["third"] = replace(member, receptor=third)
    geometry = control_pair["geometry"]["member"]
    lengths = list(geometry.lengths)
    lengths[3] = (4.0,)
    control_pair["geometry"]["third"] = replace(
        geometry, receptor=third, lengths=lengths
    )

    candidate = prioritize_residue_matched_state_sites(
        **control_pair, minimum_controls=2
    ).sites[0]
    assert candidate.control_sets == {0: (1, 2)}
    assert tuple(row.alternative_state for row in candidate.contrasts) == (
        "member",
        "member",
        "third",
        "third",
    )
    assert candidate.score == 0.5


def test_state_residue_controls_record_missing_state_geometry_and_configurations(
    control_pair,
):
    member_geometry = control_pair["geometry"]["member"]
    control_pair["geometry"]["member"] = replace(
        member_geometry,
        source_atoms=member_geometry.source_atoms[1:],
        lengths=member_geometry.lengths[1:],
    )
    candidate = prioritize_residue_matched_state_sites(**control_pair).sites[0]
    assert candidate.status == "missing_distances"
    assert candidate.control_sets == {}

    member = control_pair["states"]["member"]
    control_pair["states"]["member"] = replace(member, responses={})
    result = prioritize_residue_matched_state_sites(**control_pair)
    assert result.common_configurations == ()
    assert all(site.status == "no_common_configurations" for site in result.sites)
    assert all(rank is None for rank in result.ranks.values())


@pytest.fixture
def state_design(control_pair):
    for label, state in control_pair["states"].items():
        receiver = 7 if state.atom_map is None else state.atom_map[7]
        for config, item in state.responses.items():
            control_value = (
                {"base": 7, "wide": 8}[config] if label == "preferred" else 6
            )
            values = [row[0] for row in item.matrix]
            if label == "preferred" and config == "wide":
                values[0] = 7
            item.receiver_atoms += (receiver,)
            item.matrix = tuple((value, control_value) for value in values)
            item.raw = ((1.0, 1.0),) * len(values)
    return control_pair


def test_design_objectives_distinguish_preference_from_preferred_state_function(
    state_design,
):
    both = {"regional_selectivity": 0, "residue_selectivity": 0}
    result = prioritize_state_design_sites(
        **state_design,
        control_regions={"control": (7,)},
        objectives={
            "joint": StateDesignObjective(both, "residue_selectivity"),
            "preferred response": StateDesignObjective(
                {**both, "preferred_regional_contrast": 0}, "residue_selectivity"
            ),
            "strict bound": StateDesignObjective(
                {"residue_selectivity": 2}, "residue_selectivity"
            ),
            "extra required": StateDesignObjective(
                both, "residue_selectivity", ("extra",)
            ),
        },
    )
    candidate = result.sites[0]
    assert candidate.scores == {
        "preferred_regional_contrast": -1,
        "regional_selectivity": 3,
        "residue_selectivity": 2,
    }
    joint = result.shortlists["joint"]
    assert joint.preferred_sites == {"candidate": (0, 8), "partial": (0, 7)}
    assert joint.decisions["candidate"].rank == joint.decisions["partial"].rank == 1
    assert joint.decisions["isolated"].status == "missing_scores"
    assert joint.decisions["isolated"].missing_scores == ("residue_selectivity",)
    preferred = result.shortlists["preferred response"].decisions["candidate"]
    assert preferred.status == "below_or_at_bound"
    assert preferred.scores_at_or_below_bound == ("preferred_regional_contrast",)
    assert (
        result.shortlists["strict bound"].decisions["candidate"].status
        == "below_or_at_bound"
    )
    coverage = result.shortlists["extra required"]
    assert coverage.missing_configurations == ("extra",)
    assert coverage.preferred_sites == {}
    assert coverage.decisions["candidate"].status == "missing_configurations"


def test_design_shortlist_passes_original_atoms_to_feature_capture(state_design):
    objective = StateDesignObjective({"residue_selectivity": 0}, "residue_selectivity")
    result = prioritize_state_design_sites(
        **state_design,
        control_regions={"control": (7,)},
        objectives={"paired": objective},
    )
    preferred = state_design["states"]["preferred"]
    assessment = assess_sites(
        preferred.responses["base"],
        receptor=preferred.receptor,
        sites=result.shortlists["paired"].preferred_sites,
        functional_atoms=state_design["functional_atoms"],
    )
    system = object()

    def capture(receptor, *, selection, structure_index, chemical_state, features):
        assert receptor is system
        assert selection == [0, 8]
        return {
            "selected_atom_indices": selection,
            "structure_index": structure_index,
            "chemical_state": chemical_state,
            "features": [],
        }

    features = capture_site_features(
        system,
        assessment,
        site_id="candidate",
        source_id=preferred.receptor.source_id,
        capture=capture,
        families=["hb donor"],
    )
    assert features.site.source_atoms == (0,)
    assert features.site.site_atoms == (0, 8)


def test_design_objective_validates_score_and_configuration_requirements():
    with pytest.raises(ValueError, match="supported score bounds"):
        StateDesignObjective({"regional_selectivity": 0}, "residue_selectivity")
    with pytest.raises(ValueError, match="finite"):
        StateDesignObjective(
            {"regional_selectivity": float("nan")}, "regional_selectivity"
        )
    with pytest.raises(ValueError, match="distinct"):
        StateDesignObjective(
            {"regional_selectivity": 0}, "regional_selectivity", ("base", "base")
        )


def test_mechanism_preserves_controls_and_masks_the_same_nodes_in_both_states(
    state_design,
):
    nx = pytest.importorskip("networkx")
    objective = StateDesignObjective(
        {"residue_selectivity": -100}, "residue_selectivity"
    )
    state_design["sites"] = {"two sources": (0, 1, 8), "single source": (0, 8)}
    design = prioritize_state_design_sites(
        **state_design,
        control_regions={"control": (7,)},
        objectives={"paired": objective},
        minimum_controls=2,
        record_source_contrasts=True,
    )
    nodes = (0, 1, 2, 3, 6)
    correlation = tuple(tuple(1.0 if x == y else 0.5 for y in nodes) for x in nodes)
    first, other = (state_design["states"][name] for name in ("preferred", "member"))
    second_axis = tuple(other.atom_map[atom] for atom in reversed(nodes))
    preferred_graph = CommunicationModel(
        first.receptor, nodes, ((0, 2), (2, 6)), correlation, "first graph"
    )
    alternate_graph = CommunicationModel(
        other.receptor,
        second_axis,
        tuple(
            (other.atom_map[left], other.atom_map[right])
            for left, right in ((1, 3), (3, 6))
        ),
        correlation,
        "alternative graph",
    )
    models = {
        "preferred": {"base": preferred_graph, "wide": preferred_graph},
        "member": {"base": alternate_graph},
    }
    result = explain_state_design_site(
        design,
        site_id="two sources",
        communication_models=models,
        graph_backend=nx,
        max_paths=1,
    )

    assert result.site.preferred_atoms == (0, 1, 8)
    assert result.control_sets == {0: (2, 3), 1: (2, 3)}
    assert result.paired_score == -48.5
    first_source, second_source = result.residue_sensitivity
    assert (first_source.score_without, first_source.score_loss) == (-50, 1.5)
    assert (second_source.score_without, second_source.score_loss) == (-47, -1.5)
    assert tuple(row.configuration for row in first_source.contrasts_without) == (
        "base",
        "wide",
    )
    assert result.communication_labels == {
        "1": ("preferred", "base"),
        "2": ("member", "base"),
    }
    assert result.missing_communication_configurations == {
        "preferred": (),
        "member": ("wide",),
    }
    assert [config.paths for config in result.communication.configurations] == [
        ((0, 2, 6),),
        ((1, 3, 6),),
    ]
    masks = {mask.atom: mask for mask in result.communication.perturbations}
    assert [row.after_path for row in masks[2].outcomes] == [None, (1, 3, 6)]
    assert [row.after_path for row in masks[3].outcomes] == [(0, 2, 6), None]

    residues = {
        0: ResidueIdentity("A", "10A", "SER"),
        2: ResidueIdentity("A", "12", "GLY"),
    }
    hypothesis = map_mutation_hypothesis(
        result,
        reference_construct="assayed reference",
        residues_by_group=residues,
    )
    assert hypothesis.source_id == result.receptor.source_id
    assert hypothesis.reference_construct == "assayed reference"
    assert hypothesis.site_id == "two sources"
    assert hypothesis.unmapped_groups == (1, 3)
    source, intermediate = hypothesis.residues
    assert source.roles == ("site_source",) and source.residue == residues[0]
    assert source.source_score_loss == 1.5
    assert intermediate.roles == ("route_mask",) and intermediate.residue == residues[2]
    assert intermediate.source_score_loss is None

    no_graphs = explain_state_design_site(
        design, site_id="single source", communication_models={}, graph_backend=None
    )
    assert no_graphs.communication is None
    assert set(no_graphs.missing_communication_configurations["preferred"]) == {
        "base",
        "wide",
    }
    assert no_graphs.residue_sensitivity[0].score_without is None
    models["member"]["base"] = replace(alternate_graph, reference_atoms=nodes)
    with pytest.raises(ValueError, match="correspondence differs"):
        explain_state_design_site(
            design, site_id="two sources", communication_models=models, graph_backend=nx
        )
