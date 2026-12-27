"""Coordinate checks for the frozen Aurora A peptide study. Requires the study providers."""

from collections import Counter
from hashlib import sha256

import bindingmt as bmt
import elastnetmt as enm
import molsysmt as msm
import numpy as np
import pyunitwizard as puw


def _source(path, entry):
    if sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
        raise ValueError(f"unexpected source for {path.name}")
    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    fields = msm.get(
        system,
        element="atom",
        chain_id=True,
        group_id=True,
        group_index=True,
        group_name=True,
        atom_name=True,
        atom_id=True,
        atom_type=True,
        output_type="dictionary",
    )
    others = {}
    mapped = {"A": [], "B": []}
    heavy = {"A": [], "B": []}
    for i, chain in enumerate(fields["chain_id"]):
        name = str(fields["group_name"][i])
        group = int(fields["group_index"][i])
        if chain != "A" and not (chain == "B" and entry["role"] == "TPX2-bound"):
            others[group] = name
            continue
        n = int(fields["group_id"][i])
        if fields["atom_name"][i] == "CA":
            mapped[chain].append([n, name, group, i, str(fields["atom_id"][i])])
        if fields["atom_type"][i] != "H" and (chain == "B" or 127 <= n <= 387):
            heavy[chain].append(i)
    lo, hi = entry["observed_A"]
    if (
        Counter(others.values()) != entry["nonpolymer"]
        or [row[0] for row in mapped["A"]] != list(range(lo, hi + 1))
        or list(
            msm.get(system, structure_indices=0, structure_chemical_state_index=True)
        )
        != [0]
    ):
        raise ValueError("unexpected crystal contents, residue order or chemical state")
    mapped["A"] = [row for row in mapped["A"] if 127 <= row[0] <= 387]
    return system, mapped, heavy, fields["group_id"]


def _interface(system, heavy, numbers, contact):
    # B includes the N of Leu22, which has no CA and hence no network node.
    result = bmt.calculate_interface_contacts(
        system,
        participants=heavy,
        structure_index=0,
        source_id="1OL5",
        cutoff=f"{contact['value']} angstrom",
        max_dense_pairs=600000,
    )
    values = result.to_dict()["analyses"]["contacts"]["calculation"]
    counts = Counter(
        (int(numbers[i]), int(numbers[j])) for i, j in values["local_pairs"]
    )
    if values["group_coverage"] != "complete" or len(counts) != len(
        values["group_pairs"]
    ):
        raise ValueError("heavy atom interface lost residue identities")
    return [[i, j, count] for (i, j), count in sorted(counts.items())]


def _distances(system, first, second):
    data = msm.structure.get_distances(
        system,
        selection=first,
        selection_2=second,
        structure_indices=0,
        pbc=False,
        use_gpu=False,
        parallel=False,
        num_threads=1,
    )
    return puw.get_value(data, to_unit="angstrom")[0]


def _match(system, receptor, partner, contacts, plan):
    """Match ordered pairs by their three distances before running any GNM."""
    limits = plan["matching"]
    start = plan["receptor"]["common"][0]
    distances = _distances(system, receptor, receptor)
    near = _distances(system, receptor, partner).min(axis=1)

    def geometry(i, j):
        return np.array(
            [distances[i - start, j - start], near[i - start], near[j - start]]
        )

    primary = plan["reporters"]["primary"]
    target = geometry(*primary)
    touching = {i for i, _, _ in contacts}
    eligible = [
        i
        for i, d in enumerate(near, start)
        if i not in touching
        and d > max(plan["model"]["cutoffs"]["values"])
        and all(abs(i - n) > limits["exclude_within_sequence"] for n in primary)
    ]
    candidates = []
    for i in eligible:
        for j in eligible:
            if i == j:
                continue
            delta = geometry(i, j) - target
            if np.max(np.abs(delta)) <= limits["max_error_each"]:
                candidates.append((float(delta @ delta), i, j))
    pairs = [plan["reporters"][key] for key in ("primary", "pilot")]
    used = set()
    for _, i, j in sorted(candidates):
        if i in used or j in used:
            continue
        pairs.append([i, j])
        used.update((i, j))
        if len(used) == 2 * limits["limit"]:
            break
    return {
        "unit": "angstrom",
        "eligible_ordered_pairs": len(candidates),
        "pairs": pairs,
        "distances": [geometry(*pair).round(6).tolist() for pair in pairs],
    }


def _network(system, atoms, cutoff, spring=1.0):
    network = enm.GaussianNetworkModel(
        system,
        selection=f"atom_index in {atoms}",
        cutoff=f"{cutoff} angstrom",
        engine="vectorized",
        pbc=False,
        spring=spring,
    )
    if network.atom_indices.tolist() != atoms:
        raise ValueError("network node order differs from the source selection")
    return network


def _readout(network, pairs, size, tol):
    """Use the full complex for pairs and relaxed reduction for receptor diagonals."""
    eigenvalues = network.get_eigenvalues()
    if abs(eigenvalues[0]) > tol or eigenvalues[1] <= tol:
        raise ValueError("expected one GNM zero mode")
    raw = network.get_fluctuations()[:size]
    relative = network.get_relative_fluctuations()[:size, :size]
    # Reverse the retention order to exercise the source map on every reduction.
    if network.n_nodes > size:
        axis = np.arange(size)[::-1]
        reduced = network.reduce(axis, environment_motion="relaxed")
        np.testing.assert_array_equal(reduced.atom_indices, network.atom_indices[axis])
        common = reduced.get_fluctuations()[::-1]
        np.testing.assert_allclose(
            relative, reduced.get_relative_fluctuations()[::-1, ::-1], atol=tol, rtol=0
        )
    else:
        common = raw
    return {
        "relative": [round(float(relative[i, j]), 12) for i, j in pairs],
        "raw": [raw[pair].round(12).tolist() for pair in pairs[:2]],
        "common": [common[pair].round(12).tolist() for pair in pairs[:2]],
    }


def _controls(tol):
    # ElastNetMT #10 control on a path with either a pendant node or a bridge.
    points = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
    results = {}
    for name, extra in [
        ("path", []),
        ("pendant", [[-1, 0, 0]]),
        ("bridge", [[0, 1, 0]]),
    ]:
        xyz = puw.quantity(np.array([points + extra], dtype=float), "nm")
        system = msm.convert(xyz, to_form="molsysmt.MolSys")
        model = _network(system, list(range(3 + len(extra))), 11)
        results[name] = _readout(model, [[0, 2]], 3, tol)
    return results


def _compare(free, bound, receptor_a, receptor_b, peptide, pairs, cutoff, model):
    """Add the cross-edge budget to the footprint or to a mobile peptide."""
    size = len(receptor_b)
    tol = model["tolerance"]
    a = _network(free, receptor_a, cutoff)
    b = _network(bound, receptor_b, cutoff)
    full = _network(bound, receptor_b + peptide, cutoff)
    links = full.contacts[:size, size:]
    footprint = np.flatnonzero(links.any(axis=1))
    inside = b.contacts[np.ix_(footprint, footprint)]
    edge_count = int(inside.sum() // 2)
    if not edge_count:
        raise ValueError("no internal edges to reinforce in the peptide footprint")
    delta = float(links.sum()) / edge_count
    patch = np.array(receptor_b)[footprint]

    def implicit(distances, atom_pairs):
        return 1.0 + delta * np.isin(atom_pairs, patch).all(axis=1)

    approx = _network(bound, receptor_b, cutoff, implicit)
    np.testing.assert_array_equal(b.contacts, approx.contacts)
    values = {
        key: _readout(net, pairs, size, tol)
        for key, net in (("A", a), ("B", b), ("I", approx))
    }
    increase = (
        approx.get_force_constant_matrix() - b.get_force_constant_matrix()
    ).trace() / 2
    if abs(increase - links.sum()) > tol:
        raise ValueError("implicit model weight does not match the cross contacts")
    explicit = []

    def mobile_spring(scale):
        def mobile(distances, atom_pairs):
            crosses = np.isin(atom_pairs, peptide).sum(axis=1) == 1
            return np.where(crosses, scale, 1.0)

        return mobile

    for weight in model["cross_weights"]:
        c = (
            full
            if weight == 1
            else _network(bound, receptor_b + peptide, cutoff, mobile_spring(weight))
        )
        np.testing.assert_array_equal(c.contacts, full.contacts)
        obs = _readout(c, pairs, size, tol)
        # Verify both original blocks off the diagonal and every cross spring.
        matrix = c.get_force_constant_matrix()
        np.testing.assert_array_equal(matrix[:size, size:], -weight * links)
        np.testing.assert_array_equal(
            np.triu(matrix[:size, :size], 1), np.triu(b.get_force_constant_matrix(), 1)
        )
        np.testing.assert_array_equal(
            np.triu(matrix[size:, size:], 1),
            -np.triu(full.contacts[size:, size:].astype(float), 1),
        )
        explicit.append({"cross_weight": weight, **obs})
    return {
        "cutoff": {"unit": "angstrom", "value": cutoff},
        "edges": {
            "A": int(a.contacts.sum() // 2),
            "B": int(b.contacts.sum() // 2),
            "peptide": int(full.contacts[size:, size:].sum() // 2),
            "reinforced": edge_count,
            "cross_nodes": np.argwhere(links).tolist(),
        },
        **values,
        "C": explicit,
    }


def measure(plan, structures):
    """Rebuild the portable observations from the two pinned mmCIF files."""
    inputs = plan["sources"]
    free, first, _, _ = _source(structures / inputs["1OL7"]["file"], inputs["1OL7"])
    bound, second, heavy, numbers = _source(
        structures / inputs["1OL5"]["file"], inputs["1OL5"]
    )
    if [r[:2] for r in first["A"]] != [r[:2] for r in second["A"]]:
        raise ValueError("incompatible receptor residues")
    a, b, peptide = (
        [row[3] for row in axis] for axis in (first["A"], second["A"], second["B"])
    )
    contacts = _interface(bound, heavy, numbers, plan["contact"])
    matches = _match(bound, b, peptide, contacts, plan)
    start = plan["receptor"]["common"][0]
    pairs = [[i - start, j - start] for i, j in matches["pairs"]]
    model = plan["model"]
    return {
        "node_fields": ["residue", "name", "group_index", "atom_index", "atom_id"],
        "maps": {"1OL7": first, "1OL5": second},
        "heavy_contacts": {"cutoff": plan["contact"], "residue_pair_counts": contacts},
        "geometry": matches,
        "unit": "dimensionless",
        "controls": _controls(model["tolerance"]),
        "comparisons": [
            _compare(free, bound, a, b, peptide, pairs, cutoff, model)
            for cutoff in model["cutoffs"]["values"]
        ],
    }
