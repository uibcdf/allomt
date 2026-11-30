from functools import partial
from types import SimpleNamespace

import pytest

from allomt import (
    ReceptorContext,
    assess_sites,
    capture_site_features,
    generate_site_pharmacophores,
)


@pytest.fixture
def assessment():
    receptor = ReceptorContext("prepared-receptor", "A+B", (0, 0, 1), 2, 3)
    response = SimpleNamespace(
        source_atoms=(0,),
        receiver_atoms=(2,),
        raw=((2.0,),),
        matrix=((2.0,),),
        normalized=False,
        n_modes=1,
        total_modes=1,
        metadata={
            "source_frame": 2,
            "units": "normalized spring units",
            "node_map": {"atom_index": [0, 2], "group_index": [0, 1]},
        },
        attribution={},
    )
    return assess_sites(
        response, receptor=receptor, sites={"site": (1, 0)}, functional_atoms=(2,)
    )


@pytest.fixture
def capture(assessment):
    return partial(
        capture_site_features,
        "system",
        assessment,
        site_id="site",
        source_id=assessment.receptor.source_id,
        families=("aromatic ring",),
    )


def _inventory(system, *, selection, structure_index, chemical_state, features):
    assert system == "system"
    assert selection == [1, 0]
    assert structure_index == 2
    assert chemical_state == 3
    assert features == ("aromatic ring",)
    return {
        "selected_atom_indices": [0, 1],
        "structure_index": 2,
        "chemical_state": 3,
        "features": [{"atom_indices": [0]}, {"atom_indices": [1]}],
    }


def test_capture_preserves_site_and_provider_context(capture, assessment):
    result = capture(capture=_inventory)
    assert result.site is assessment.sites[0]
    assert result.site.source_atoms == (0,)
    assert result.site.site_atoms == (1, 0)
    assert result.inventory["features"][1]["atom_indices"] == [1]


def test_source_and_capture_mismatches_are_rejected(capture):
    with pytest.raises(ValueError, match="source_id"):
        capture(capture=_inventory, source_id="other preparation")
    with pytest.raises(KeyError, match="missing"):
        capture(capture=_inventory, site_id="missing")

    def changed_frame(*args, **kwargs):
        return dict(_inventory(*args, **kwargs), structure_index=1)

    with pytest.raises(ValueError, match="assessed frame"):
        capture(capture=changed_frame)

    def changed_participants(*args, **kwargs):
        return dict(_inventory(*args, **kwargs), features=[{"atom_indices": [0, 2]}])

    with pytest.raises(ValueError, match="feature atoms must belong"):
        capture(capture=changed_participants)


def test_capture_propagates_provider_failure(capture):
    failure = RuntimeError("incomplete chemical connectivity")

    def unavailable(*args, **kwargs):
        raise failure

    with pytest.raises(RuntimeError) as error:
        capture(capture=unavailable)
    assert error.value is failure


@pytest.mark.parametrize("atoms", [[1], [0]])
def test_generated_models_preserve_source_feature_link(capture, atoms):
    features = capture(capture=_inventory)
    interaction = SimpleNamespace(
        feature_name="aromatic ring",
        metadata={
            "atom_indices": atoms,
            "source_feature_index": 1,
            "structure_index": 2,
            "chemical_state": 3,
        },
    )
    model = SimpleNamespace(interaction_sites=[interaction])
    report = {"status": "enumerated", "enumeration": {"remaining": 1}}

    def generate(inventory):
        assert inventory is features.inventory
        return {"models": [model], "report": report, "complete": False}

    if atoms == [0]:
        with pytest.raises(ValueError, match="match the source feature"):
            generate_site_pharmacophores(features, generate=generate)
        return
    result = generate_site_pharmacophores(features, generate=generate)
    assert result.features is features
    assert result.models == (model,)
    assert result.report == report
    assert not result.complete


def test_empty_enumeration_retains_provider_status(capture):
    features = capture(capture=_inventory)

    def generate(inventory):
        return {
            "models": [],
            "report": {"status": "no_supported_features"},
            "complete": True,
        }

    result = generate_site_pharmacophores(features, generate=generate)
    assert result.models == ()
    assert result.report["status"] == "no_supported_features"
    assert result.complete
