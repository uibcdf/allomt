"""Coordinate measurements for the frozen maltose comparison (#44)."""

from collections import Counter
from hashlib import sha256
from itertools import combinations

import molsysmt as msm
import numpy as np
import pyunitwizard as puw
from _partner_mechanics import (
    Structure,
    compare,
    contacts,
    distances,
    network,
    projected_variances,
)


def _load(plan, structures, code, alt="A"):
    path = structures / f"{code}.pdb"
    if sha256(path.read_bytes()).hexdigest() != plan["structures"][code]["sha256"]:
        raise ValueError(f"unexpected PDB file for {code}")
    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    f = msm.get(
        system,
        element="atom",
        group_name=True,
        atom_name=True,
        atom_type=True,
        chain_id=True,
        group_id=True,
        group_type=True,
        alternate_location=True,
        output_type="dictionary",
    )
    sites = f["alternate_location"]
    if sites and sites[0]:
        if code != "3PGF" or any(
            alt not in v["location_id"] for v in sites[0].values()
        ):
            raise ValueError("unresolved alternate location")
        msm.build.solve_atoms_with_alternate_location(
            system, selection=list(sites[0]), location_id=alt
        )
    heavy = {k: [] for k in ("A", "B", "H", "L")}
    ca, sequence = {}, {}
    for i, chain in enumerate(f["chain_id"]):
        if f["atom_type"][i] in ("H", "D"):
            continue
        if f["group_type"][i] == "amino acid" and chain in ("A", "H", "L"):
            heavy[chain].append(i)
            if chain == "A" and f["atom_name"][i] == "CA":
                n = int(f["group_id"][i])
                if n in ca:
                    raise ValueError("ambiguous MBP position")
                ca[n] = i
                sequence[n] = str(f["group_name"][i])
        if chain == "B" and f["group_name"][i] == "GLC":
            heavy["B"].append(i)
    if code != "3PGF" and list(ca) != list(range(1, 371)):
        raise ValueError("incomplete receptor map")
    if code == "1OMP":
        if heavy["B"]:
            raise ValueError("unexpected sugar in free receptor")
    else:
        sugar = [(int(f["group_id"][i]), str(f["atom_name"][i])) for i in heavy["B"]]
        expected = {
            (n, f"{element}{a}")
            for n in (1, 2)
            for element in ("C", "O")
            for a in range(1, 7)
        } - {(2, "O1")}
        if set(sugar) != expected or len(sugar) != len(expected):
            raise ValueError("require both glucose groups of maltose")
    return Structure(code, system, f, heavy, ca, sequence)


def _epitope(plan, source, free, bound, alt):
    limits = plan["contacts"]["epitope_cutoffs"]
    interface = {
        (a, b): contacts(source, a, b, max(limits))
        for a, b in (("A", "B"), ("A", "H"), ("A", "L"), ("B", "H"), ("B", "L"))
    }
    for cutoff in limits:

        def positions(a, b):
            return [n for n, d in interface[a, b] if d <= cutoff]

        epitope = {chain: sorted(set(positions("A", chain))) for chain in ("H", "L")}
        residues = sorted(set(epitope["H"] + epitope["L"]))
        mapped = [n for n in residues if free.sequence.get(n) == source.sequence[n]]
        if len(mapped) < 3:
            raise ValueError("insufficient mapped epitope")

        def profile(s):
            atoms = [s.ca[n] for n in mapped]
            return distances(s, atoms, atoms)[np.triu_indices(len(atoms), k=1)]

        target = profile(source)
        yield {
            "alternate": alt,
            "cutoff": cutoff,
            "epitope": epitope,
            "unmapped": sorted(set(residues) - set(mapped)),
            "sugar_site": sorted(set(positions("A", "B"))),
            "sugar_antibody_contacts": {k: len(positions("B", k)) for k in ("H", "L")},
            "distance_rmse": {
                s.code: round(float(np.mean((profile(s) - target) ** 2) ** 0.5), 8)
                for s in (free, bound)
            },
        }


def _matched(plan, free, bound, direct):
    limits = plan["controls"]
    ca = list(bound.ca.values())
    d = distances(bound, ca, ca)
    a = distances(free, list(free.ca.values()), list(free.ca.values()))
    near = distances(bound, ca, bound.heavy["B"]).min(axis=1)
    anchors = list(
        dict.fromkeys(
            tuple(pair)
            for item in plan["tmFRET"]["samples"].values()
            for pair in item["anchors"]
        )
    )
    excluded = {i for pair in anchors for i in pair}
    eligible = [
        n
        for n, dist in enumerate(near, 1)
        if n not in direct
        and dist > max(plan["model"]["cutoffs_angstrom"])
        and min(abs(n - j) for j in excluded) > limits["exclude_sequence"]
    ]

    def describe(i, j):
        return [d[i - 1, j - 1], near[i - 1], near[j - 1]]

    results = []
    for anchor in anchors:
        target = np.array(describe(*anchor))
        candidates = []
        for i, j in combinations(eligible, 2):
            for x, y in ((i, j), (j, i)):
                diff = np.array(describe(x, y)) - target
                if np.max(abs(diff)) <= limits["caliper_angstrom"]:
                    candidates.append((float(diff @ diff), x, y))
        used = set()
        pairs = [anchor]
        for _, i, j in sorted(candidates):
            if not used.intersection((i, j)):
                pairs.append((i, j))
                used.update((i, j))
            if len(pairs) > limits["limit"]:
                break
        if len(pairs) <= limits["minimum"]:
            raise ValueError("too few matched pairs")
        results.append(
            {
                "candidates": len(candidates),
                "pairs": [list(p) for p in pairs],
                "descriptors": np.array([describe(*p) for p in pairs])
                .round(6)
                .tolist(),
                "free_distance": round(float(a[anchor[0] - 1, anchor[1] - 1]), 6),
            }
        )
    return results


def _project(net, pairs, size, model):
    """Check the observable on the full and relaxed receptor axes."""
    projected = projected_variances(net, pairs, model)
    if net.n_nodes > size:
        axis = np.arange(size)[::-1]
        relaxed = net.reduce(axis, environment_motion="relaxed")
        np.testing.assert_array_equal(relaxed.atom_indices, net.atom_indices[axis])
        # Each equal and opposite force pair has zero net force and torque.
        # Check its extension and the force balance on the relaxed receptor.
        operator = relaxed.get_force_constant_matrix()
        coords = msm.get(
            net.molecular_system,
            element="atom",
            selection=net.atom_indices[:size],
            structure_indices=0,
            coordinates=True,
        )
        xyz = puw.get_value(coords, to_unit="angstrom")[0]
        for (i, j), variance in zip(pairs, projected, strict=True):
            direction = xyz[i] - xyz[j]
            direction /= np.linalg.norm(direction)
            forces = np.zeros_like(xyz)
            forces[i], forces[j] = direction, -direction
            response = net.respond_to_force(
                [direction, -direction], sources=[int(i), int(j)], receivers=axis
            )
            np.testing.assert_allclose(
                operator @ response.ravel(),
                forces[axis].ravel(),
                atol=model["tolerance"],
                rtol=0,
            )
            np.testing.assert_allclose(
                np.sum(response * forces[axis]),
                variance,
                atol=model["tolerance"],
                rtol=0,
            )
    return projected.round(11).tolist()


def _comparison(free, bound, pairs, model, cutoff):
    ligand = bound.heavy["B"]
    carbons = [i for i in ligand if bound.fields["atom_type"][i] == "C"]
    if len(carbons) != 12:
        raise ValueError("expected two glucose carbon skeletons")
    size = len(bound.ca)
    a = network(free, [], cutoff, model)
    result = compare(bound, ligand, pairs, cutoff, model, _project)
    reduced = network(bound, carbons, cutoff, model)
    np.testing.assert_array_equal(
        reduced.contacts[:size, :size], network(bound, [], cutoff, model).contacts
    )
    return {
        **result,
        "A": _project(a, pairs, size, model),
        "carbon": _project(reduced, pairs, size, model),
        "carbon_footprint": (
            np.flatnonzero(reduced.contacts[:size, size:].any(axis=1)) + 1
        ).tolist(),
    }


def measure(plan, structures):
    """Use the same controls at all cutoffs and the antibody solely for mapping."""
    free, bound = (_load(plan, structures, code) for code in ("1OMP", "1ANF"))
    if free.sequence != bound.sequence:
        raise ValueError("receptor sequences differ")
    counts = Counter(
        n for n, _ in contacts(bound, "A", "B", plan["contacts"]["cutoff"])
    )
    panels = _matched(plan, free, bound, counts)
    pairs = np.array([p for panel in panels for p in panel["pairs"]]) - 1
    interface = []
    for alt in ("A", "B"):
        source = _load(plan, structures, "3PGF", alt)
        if set(free.ca) - set(source.ca) != set(range(166, 175)) | {368, 369, 370} or [
            n for n in source.ca if source.sequence[n] != free.sequence.get(n)
        ] != [367]:
            raise ValueError("unexpected 3PGF sequence or gaps")
        interface.extend(_epitope(plan, source, free, bound, alt))
    model = plan["model"]
    return {
        "sequence": " ".join(free.sequence.values()),
        "unit": "dimensionless",
        "distance_unit": "angstrom",
        "sugar_contacts": [[n, c] for n, c in sorted(counts.items())],
        "matched": panels,
        "interface": interface,
        "comparisons": [
            _comparison(free, bound, pairs, model, c) for c in model["cutoffs_angstrom"]
        ],
    }
