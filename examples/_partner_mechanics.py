"""Compose MolSysSuite measurements for the MBP and A2A partner studies."""

from typing import NamedTuple

import bindingmt as bmt
import elastnetmt as enm
import molsysmt as msm
import numpy as np
import pyunitwizard as puw
from pyunitwizard.record import QuantityRecord


class Structure(NamedTuple):
    code: str
    system: object
    fields: dict
    heavy: dict
    ca: dict
    sequence: dict


def distances(source, first, second):
    distances = msm.structure.get_distances(
        source.system,
        selection=first,
        selection_2=second,
        structure_indices=0,
        pbc=False,
        use_gpu=False,
        parallel=False,
        num_threads=1,
    )
    return puw.get_value(distances, to_unit="angstrom")[0]


def contacts(source, left, right, limit):
    """Return the first participant residue number and distance for each observed atom pair."""
    result = bmt.calculate_interface_contacts(
        source.system,
        participants={k: source.heavy[k] for k in (left, right)},
        source_id=source.code,
        structure_index=0,
        cutoff=f"{limit} angstrom",
        max_dense_pairs=5000000,
    )
    calc = result.to_dict()["analyses"]["contacts"]["calculation"]
    if calc["group_coverage"] != "complete":
        raise ValueError("incomplete contact map")
    lengths = QuantityRecord.from_dict(calc["distances"]).to_quantity(
        field="bindingmt.contacts.distances",
        unit="angstrom",
        dimensionality={"[L]": 1},
        form="pint",
    )
    return [
        (int(source.fields["group_id"][i]), float(d))
        for (i, _), d in zip(
            calc["local_pairs"], puw.get_value(lengths, to_unit="angstrom"), strict=True
        )
    ]


def network(source, extra, cutoff, model, spring=1.0):
    axes = list(source.ca.values()) + sorted(extra)
    net = enm.AnisotropicNetworkModel(
        source.system,
        selection=f"atom_index in {axes}",
        cutoff=f"{cutoff} angstrom",
        pbc=model["pbc"],
        engine=model["engine"],
        spring=spring,
    )
    np.testing.assert_array_equal(net.atom_indices, axes)
    return net


def projected_variances(net, pairs, model):
    values = net.get_eigenvalues()
    if net.n_zero_modes != 6 or len(values) != 3 * net.n_nodes - 6 or min(values) <= 0:
        raise ValueError("expected six rigid motions")
    return net.get_distance_fluctuations(pairs, n_modes=model["modes"])


def reinforced_network(bound, background, cutoff, model, patch_atoms, extra):
    """Add the same spring increment to each existing edge inside the footprint."""

    def reinforce(distances, atom_pairs):
        return 1.0 + extra * np.isin(atom_pairs, patch_atoms).all(axis=1)

    return network(bound, list(background), cutoff, model, reinforce)


def compare(
    bound, partner, pairs, cutoff, model, project, *, background=(), weights=None
):
    """Hold the receptor and any co-ligand fixed across B, I and C.

    A co-ligand is mobile in all three models. Its atoms can follow the protein
    partner in the file. Identify nodes by atom index when comparing blocks.
    """
    size = len(bound.ca)
    b = network(bound, list(background), cutoff, model)
    extra_atoms = [*partner, *background]
    full = network(bound, extra_atoms, cutoff, model)
    shared = np.flatnonzero(np.isin(full.atom_indices, b.atom_indices))
    other = np.flatnonzero(np.isin(full.atom_indices, partner))
    np.testing.assert_array_equal(full.atom_indices[shared], b.atom_indices)
    links = full.contacts[np.ix_(shared, other)]
    if not links.any() or links[size:].any():
        raise ValueError("missing partner edges or direct co-ligand contact")
    patch = np.flatnonzero(links.any(axis=1))
    inside = int(b.contacts[np.ix_(patch, patch)].sum() // 2)
    if not inside:
        raise ValueError("empty contact footprint")
    extra = float(links.sum()) / inside
    patch_atoms = b.atom_indices[patch]

    implicit = reinforced_network(bound, background, cutoff, model, patch_atoms, extra)
    np.testing.assert_array_equal(implicit.contacts, b.contacts)
    increment = (
        np.trace(implicit.get_force_constant_matrix() - b.get_force_constant_matrix())
        / 2
    )
    tol = model["tolerance"]
    if abs(increment - links.sum()) > tol:
        raise ValueError("implicit spring budget mismatch")

    def across(weight):
        def spring(distances, atom_pairs):
            return np.where(np.isin(atom_pairs, partner).sum(axis=1) == 1, weight, 1.0)

        return spring

    values = {k: project(n, pairs, size, model) for k, n in (("B", b), ("I", implicit))}
    coordinates = (3 * shared[:, None] + np.arange(3)).ravel()
    mobile = []
    for weight in model["weights"] if weights is None else weights:
        net = (
            full
            if weight == 1
            else network(bound, extra_atoms, cutoff, model, across(weight))
        )
        np.testing.assert_array_equal(net.contacts, full.contacts)
        np.testing.assert_array_equal(net.contacts[np.ix_(shared, shared)], b.contacts)
        block = net.get_force_constant_matrix()[np.ix_(coordinates, coordinates)]
        change = np.trace(block - b.get_force_constant_matrix())
        if abs(change - weight * links.sum()) > tol:
            raise ValueError("incorrect cross weights")
        mobile.append({"weight": weight, "values": project(net, pairs, size, model)})
    return {
        "cutoff": cutoff,
        **values,
        "C": mobile,
        "cross_edges": int(links.sum()),
        "internal_edges": inside,
        "footprint": np.array(list(bound.ca))[patch].tolist(),
    }
