import pytest

from allomt import ReceptorContext, ResidueContacts, extract_distal_footprints


@pytest.fixture
def graph_inputs():
    nx = pytest.importorskip("networkx")
    receptor = ReceptorContext(
        "analytic", "A", (10, 10, 11, 12, 13, 14, 15, None, 16, 12)
    )
    contacts = ResidueContacts(
        receptor,
        (10, 11, 12, 13, 14, 15),
        ((10, 11), (11, 12), (12, 13), (13, 14), (11, 15), (15, 13)),
        "analytic residue contacts",
    )
    return contacts, {
        "functional_atoms": (9,),
        "graph_backend": nx,
        "minimum_groups": 2,
    }


def test_functional_bridge_removal_preserves_separate_original_selections(graph_inputs):
    contacts, options = graph_inputs
    sites = {
        "broad": (0, 1, 2, 3, 4, 5, 7, 8),
        "repeat": (2, 1, 0),
        "sparse": (0, 4),
        "functional": (3, 9),
    }
    result = extract_distal_footprints(contacts, sites=sites, **options)
    broad, repeat, sparse, functional = result.pockets

    assert broad.parent.atoms == sites["broad"]
    assert broad.removed_functional_atoms == (3,)
    assert broad.atoms_without_contact_coverage == (7, 8)
    assert [site.groups for site in broad.footprints] == [(10, 11), (13, 14)]
    assert repeat.footprints == broad.footprints[:1]
    assert sparse.discarded_components == ((10,), (13,))
    assert functional.removed_functional_atoms == (3, 9)
    assert sparse.footprints == functional.footprints == ()
    assert result.functional_groups == (12,)
    assert result.sites == {"broad/1": (0, 1, 2), "broad/2": (4, 5)}


def test_distal_extraction_distinguishes_missing_contacts_from_isolation(graph_inputs):
    contacts, options = graph_inputs
    result = extract_distal_footprints(
        contacts, sites={"mixed": (6, 8)}, **(options | {"minimum_groups": 1})
    )
    (pocket,) = result.pockets
    assert pocket.atoms_without_contact_coverage == (8,)
    assert result.sites == {"mixed/1": (6,)}


def test_contact_endpoints_must_have_declared_coverage(graph_inputs):
    contacts, options = graph_inputs
    mismapped = ResidueContacts(
        contacts.receptor, (10,), ((10, 13),), contacts.provenance
    )
    with pytest.raises(ValueError, match="every contact endpoint"):
        extract_distal_footprints(mismapped, sites={}, **options)
