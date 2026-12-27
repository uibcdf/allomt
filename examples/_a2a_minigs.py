"""Remeasure the A2A and mini-Gs calibration from two deposited mmCIF files."""

from hashlib import sha256
from itertools import permutations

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


def _load(plan, structures, code):
    path = structures / f"{code}.cif"
    if sha256(path.read_bytes()).hexdigest() != plan["structures"][code]["sha256"]:
        raise ValueError(f"unexpected mmCIF file for {code}")
    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    fields = msm.get(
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
    if fields["alternate_location"] and fields["alternate_location"][0]:
        raise ValueError("unresolved alternate locations")
    return system, fields


def _assembly(plan, entry, code, receptor, agonist, partner):
    system, f = entry
    heavy = {"R": [], "L": [], "G": []}
    ca, sequence, g = {}, {}, {}
    lo, hi = plan["selection"]["receptor_range"]
    for i, chain in enumerate(f["chain_id"]):
        if chain not in (receptor, agonist, partner) or f["atom_type"][i] in ("H", "D"):
            continue
        n = int(f["group_id"][i])
        residue = str(f["group_name"][i])
        if chain == agonist:
            if n != 400 or residue != "NEC":
                raise ValueError("wrong agonist")
            heavy["L"].append(i)
            continue
        if f["group_type"][i] != "amino acid" or (
            chain == receptor and not lo <= n <= hi
        ):
            continue
        key, axis = ("R", ca) if chain == receptor else ("G", g)
        heavy[key].append(i)
        if f["atom_name"][i] == "CA":
            if n in axis:
                raise ValueError("ambiguous residue identity")
            axis[n] = i
            if key == "R":
                sequence[n] = residue
    if sorted(f["atom_name"][i] for i in heavy["L"]) != sorted(
        plan["selection"]["agonist_atoms"]
    ):
        raise ValueError("incomplete NECA")
    if bool(g) != bool(partner):
        raise ValueError("unexpected partner coverage")
    return Structure(code, system, f, heavy, ca, sequence), g


def _interfaces(plan, source):
    limits = plan["contacts"]["cutoffs"]
    observed = {}
    for kind in ("RL", "RG", "LG") if source.heavy["G"] else ("RL",):
        observed[kind] = contacts(source, *kind, max(limits))
    records = []
    for cutoff in limits:
        row = {"cutoff": cutoff}
        for kind, pairs in observed.items():
            residues = [n for n, d in pairs if d <= cutoff]
            row[kind] = len(residues) if kind == "LG" else sorted(set(residues))
        records.append(row)
    return records


def _match(plan, reference, bound, partners, blocked):
    """Match each panel jointly across both copies in the same crystal."""
    limits = plan["controls"]
    axis = list(reference.ca)
    anchors = [plan["reporters"][key] for key in ("primary", "secondary")]
    positions = {n: i for i, n in enumerate(axis)}
    r = list(reference.ca.values())
    refdist = distances(reference, r, r)
    pair_dist, near = [], []
    for source, g in zip(bound, partners, strict=True):
        atoms = list(source.ca.values())
        pair_dist.append(distances(source, atoms, atoms))
        near.append(distances(source, atoms, list(g.values())).min(axis=1))

    def geometry(pair):
        i, j = (positions[n] for n in pair)
        return np.array(
            [[d[i, j], m[i], m[j]] for d, m in zip(pair_dist, near, strict=True)]
        )

    eligible = [
        n
        for i, n in enumerate(axis)
        if n not in blocked
        and min(v[i] for v in near) > max(plan["model"]["cutoffs_angstrom"])
        and min(abs(n - k) for p in anchors for k in p) > limits["exclude_sequence"]
    ]
    results = []
    for anchor in anchors:
        target = geometry(anchor)
        candidates = []
        for pair in permutations(eligible, 2):
            diff = geometry(pair) - target
            if np.max(np.abs(diff)) <= limits["caliper_angstrom"]:
                candidates.append((float(np.sum(diff**2)), pair))
        used, pairs = set(), [anchor]
        for _, pair in sorted(candidates):
            if not used.intersection(pair):
                pairs.append(list(pair))
                used.update(pair)
            if len(pairs) == 1 + limits["limit"]:
                break
        if len(pairs) - 1 < limits["minimum"]:
            raise ValueError("too few controls")
        i, j = (positions[n] for n in anchor)
        results.append(
            {
                "pairs": pairs,
                "candidates": len(candidates),
                "reference_distance": round(float(refdist[i, j]), 6),
                "geometry": [geometry(p).round(6).tolist() for p in pairs],
            }
        )
    return results


def _project(net, pairs, size, model):
    """Check the two reporters using equal and opposite forces along each pair."""
    values = projected_variances(net, pairs, model)
    coords = msm.get(
        net.molecular_system,
        element="atom",
        selection=net.atom_indices[:size],
        structure_indices=0,
        coordinates=True,
    )
    xyz = puw.get_value(coords, to_unit="angstrom")[0]
    # Both reporters come first. Reverse the receiver order to test identity handling.
    for (i, j), variance in zip(pairs[:2].tolist(), values[:2], strict=True):
        direction = xyz[i] - xyz[j]
        direction /= np.linalg.norm(direction)
        dj, di = net.respond_to_force(
            [direction, -direction], sources=[i, j], receivers=[j, i]
        )
        np.testing.assert_allclose(
            (di - dj) @ direction, variance, atol=model["tolerance"], rtol=0
        )
    return values.round(11).tolist()


def _common(maps):
    return sorted(set.intersection(*(set(axis) for axis in maps)))


def measure(plan, structures):
    """Measure both interfaces before restricting the mechanical model to common sites."""
    selection = plan["selection"]
    entries = {code: _load(plan, structures, code) for code in plan["structures"]}
    raw, partner_maps = zip(
        *[
            _assembly(plan, entries[code], code, *chains)
            for code, *chains in selection["assemblies"]
        ],
        strict=True,
    )
    sites = [_interfaces(plan, s) for s in raw]
    axis = _common([s.ca for s in raw])
    receptor = [s._replace(ca={n: s.ca[n] for n in axis}) for s in raw]
    reference, *bound = receptor
    partners = partner_maps[1:]
    common = _common(partners)
    for key, numbers in (("common_receptor", axis), ("common_partner", common)):
        if numbers != [n for lo, hi in selection[key] for n in range(lo, hi + 1)]:
            raise ValueError(f"unexpected map for {key}")
    names = bound[0].fields["group_name"]
    if any(names[partners[0][n]] != names[partners[1][n]] for n in common):
        raise ValueError("mini-Gs sequences differ")
    blocked = {
        n
        for rows in sites
        for row in rows
        for key in ("RL", "RG")
        for n in row.get(key, ())
    }
    panels = _match(plan, reference, bound, partners, blocked)
    ordered = [m["pairs"][0] for m in panels] + [
        p for m in panels for p in m["pairs"][1:]
    ]
    pairs = np.array([[axis.index(n) for n in p] for p in ordered])
    model = plan["model"]
    data = {
        "unit": model["unit"],
        "distance_unit": "angstrom",
        "maps": [
            {
                "chains": chains,
                "residues": list(s.ca),
                "sequence": " ".join(s.sequence.values()),
                "partner": list(g),
                "contacts": site,
                "closest_LG": round(
                    float(distances(s, s.heavy["L"], s.heavy["G"]).min()), 6
                )
                if g
                else None,
            }
            for chains, s, g, site in zip(
                selection["assemblies"], raw, partner_maps, sites, strict=True
            )
        ],
        "matched": panels,
        "comparisons": [],
    }
    for cutoff in model["cutoffs_angstrom"]:
        a = {}
        for ligand in (False, True):
            net = network(
                reference, reference.heavy["L"] if ligand else [], cutoff, model
            )
            a[ligand] = _project(net, pairs, len(axis), model)
        for source, g, chains in zip(
            bound, partners, selection["assemblies"][1:], strict=True
        ):
            for variant in model["variants"]:
                ligand = variant == "agonist"
                mobile = [g[n] for n in (common if variant == "common" else g)]
                comparison = compare(
                    source,
                    mobile,
                    pairs,
                    cutoff,
                    model,
                    _project,
                    background=source.heavy["L"] if ligand else (),
                    weights=None if variant == "primary" else [1],
                )
                data["comparisons"].append(
                    {
                        "copy": chains[1] + chains[3],
                        "variant": variant,
                        "A": a[ligand],
                        **comparison,
                    }
                )
    return data
