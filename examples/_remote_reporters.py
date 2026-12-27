"""Compose the coordinate and mechanical measurements for AlloMT #50."""

from hashlib import sha256

import molsysmt as msm
import numpy as np
from _mbp_maltose import _matched
from _partner_mechanics import (
    Structure,
    compare,
    contacts,
    distances,
    network,
    projected_variances,
)


def _project(net, pairs, size, model):
    if np.any(pairs < 0) or np.any(pairs >= size):
        raise ValueError("pair outside receptor map")
    return projected_variances(net, pairs, model).round(11).tolist()


def _load(plan, spec, code, chain, alt, structures):
    path = structures / f"{code}.pdb"
    if sha256(path.read_bytes()).hexdigest() != plan["structures"][code]:
        raise ValueError(f"unexpected PDB file for {code}")
    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    f = msm.get(
        system,
        element="atom",
        atom_name=True,
        atom_type=True,
        group_name=True,
        group_id=True,
        group_type=True,
        chain_id=True,
        alternate_location=True,
        output_type="dictionary",
    )
    sites = f["alternate_location"][0]
    selected = [i for i, site in sites.items() if alt in site["location_id"]]
    if not selected or any(
        alt not in site["location_id"] and len(site["location_id"]) != 1
        for site in sites.values()
    ):
        raise ValueError("unresolved alternate locations")
    msm.build.solve_atoms_with_alternate_location(
        system, selection=selected, location_id=alt
    )
    # The ligand itself has an alpha carbon in 4KQP. Separate it by
    # author position before constructing the amino-acid map.
    ligand, position, names = spec["partners"]
    receptor, partner, ca, sequence = [], [], {}, {}
    for i, c in enumerate(f["chain_id"]):
        if chain != c or f["atom_type"][i] in ("H", "D"):
            continue
        n = int(f["group_id"][i])
        residue = str(f["group_name"][i])
        if (residue, n) == (ligand, position):
            partner.append(i)
        elif f["group_type"][i] == "amino acid" and spec["first"] <= n <= spec["last"]:
            receptor.append(i)
            if f["atom_name"][i] == "CA":
                if n in ca:
                    raise ValueError("ambiguous position")
                ca[n], sequence[n] = i, residue

    expected = names if code == spec["bound"] else []
    if sorted(f["atom_name"][i] for i in partner) != sorted(expected):
        raise ValueError("unexpected partner map")
    if any(sequence.get(int(n)) != res for n, res in spec["anchors"].items()):
        raise ValueError("unexpected reporter identity")
    # A and B denote participants in the comparison helpers, independent
    # of the PDB chain letters.
    return Structure(code, system, f, {"A": receptor, "B": partner}, ca, sequence)


def _crop(source, first, last):
    positions = range(first, last + 1)
    if not all(n in source.ca for n in positions):
        raise ValueError("incomplete common receptor")
    return source._replace(
        ca={n: source.ca[n] for n in positions},
        sequence={n: source.sequence[n] for n in positions},
    )


def _clearance(plan, spec, source):
    partner = source.heavy["B"]
    near = distances(source, list(source.ca.values()), partner)
    atom_pairs = contacts(source, "A", "B", plan["contact"])
    footprint = sorted({n for n, _ in atom_pairs})
    model = plan["model"]
    for cutoff in model["cutoffs_angstrom"]:
        net = network(source, partner, cutoff, model)
        block = net.contacts[: len(source.ca), len(source.ca) :]
        np.testing.assert_array_equal(block, near <= cutoff)

    minimum = dict(zip(source.ca, near.min(axis=1), strict=True))
    return {
        "contacts": footprint,
        "springs": [
            n for n, d in minimum.items() if d <= max(model["cutoffs_angstrom"])
        ],
        "clearance": {n: round(float(minimum[int(n)]), 6) for n in spec["anchors"]},
    }


def _panels(plan, spec, free, bound, geometry):
    blocked = {n for row in geometry.values() for n in row["contacts"] + row["springs"]}
    pairs = [p for p in spec["pairs"] if not blocked.intersection(p)]
    if not pairs:
        return []
    limit = min(last for _, last in spec["references"])
    for n in bound.ca:
        if n > limit or any(
            abs(n - int(m)) <= plan["controls"]["exclude_sequence"]
            for m in spec["anchors"]
        ):
            blocked.add(n)
    # The frozen #46 matcher takes consecutive one-based positions.
    offset = spec["first"] - 1
    anchors = [[i - offset, j - offset] for i, j in pairs]
    settings = {**plan, "tmFRET": {"samples": {"panel": {"anchors": anchors}}}}
    panels = _matched(settings, free, bound, {n - offset for n in blocked})
    for panel in panels:
        panel["pairs"] = [[i + offset, j + offset] for i, j in panel["pairs"]]
    return panels


def _system(plan, spec, structures):
    def copies(code, chain):
        return {
            alt: _load(plan, spec, code, chain, alt, structures)
            for alt in plan["locations"]
        }

    bound = copies(spec["bound"], spec["chain"])
    free = {chain: copies(spec["free"], chain) for chain, _ in spec["references"]}
    primary = free[spec["references"][0][0]]["A"]
    order = list(range(spec["first"], spec["last"] + 1))
    if (
        list(primary.ca) != order
        or list(bound["A"].ca) != order
        or primary.sequence != bound["A"].sequence
    ):
        raise ValueError("inconsistent primary maps")
    geometry = {alt: _clearance(plan, spec, s) for alt, s in bound.items()}
    panels = _panels(plan, spec, primary, bound["A"], geometry)
    result = {"geometry": geometry, "panels": panels, "comparisons": []}
    if not panels:
        return result
    pairs = np.array([p for panel in panels for p in panel["pairs"]]) - spec["first"]
    model = plan["model"]
    for last in dict.fromkeys(n for _, n in spec["references"]):
        sources = {alt: _crop(s, spec["first"], last) for alt, s in bound.items()}
        references = {
            f"{chain}.{alt}": _crop(s, spec["first"], last)
            for chain, end in spec["references"]
            if end == last
            for alt, s in free[chain].items()
        }
        if any(
            s.sequence != sources["A"].sequence
            for s in [*references.values(), *sources.values()]
        ):
            raise ValueError("inconsistent common maps")
        for cutoff in model["cutoffs_angstrom"]:
            unoccupied = {
                key: _project(network(s, [], cutoff, model), pairs, len(s.ca), model)
                for key, s in references.items()
            }
            occupied = {
                key: compare(s, s.heavy["B"], pairs, cutoff, model, _project)
                for key, s in sources.items()
            }
            for alt, row in occupied.items():
                expected = [n for n in geometry[alt]["springs"] if n <= last]
                if (
                    cutoff == max(model["cutoffs_angstrom"])
                    and row["footprint"] != expected
                ):
                    raise ValueError("footprint changed on cropping")
                if set(row["footprint"]).intersection(pairs.ravel() + spec["first"]):
                    raise ValueError("direct spring at retained position")
            result["comparisons"].append(
                {"last": last, "cutoff": cutoff, "free": unoccupied, "bound": occupied}
            )
    return result


def measure(plan, structures):
    """Rebuild the fixed-unit input to the six-pair comparison."""
    if plan["distance_unit"] != "angstrom" or plan["model"]["unit"] != "dimensionless":
        raise ValueError("unexpected protocol units")
    return {
        "distance_unit": "angstrom",
        "unit": "dimensionless",
        "systems": {
            name: _system(plan, spec, structures)
            for name, spec in plan["systems"].items()
        },
    }
