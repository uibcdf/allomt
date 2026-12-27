"""Remeasure the PDZ3 study with MolSysMT, BindingMT and ElastNetMT."""

from collections import Counter
from hashlib import sha256
from typing import NamedTuple

import bindingmt as bmt
import elastnetmt as enm
import molsysmt as msm
import numpy as np


class _Structure(NamedTuple):
    system: object
    receptor: dict
    peptide: dict
    names: dict
    heavy: dict
    numbers: list


def _source(path, digest, plan, *, switch=False):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"unexpected source for {path.name}")
    selection = plan["selection"]
    system = msm.convert(
        path, to_form="molsysmt.MolSys", structure_indices=selection["structure_index"]
    )
    fields = msm.get(
        system,
        element="atom",
        chain_id=True,
        group_id=True,
        group_name=True,
        group_type=True,
        atom_type=True,
        atom_name=True,
        alternate_location=True,
        output_type="dictionary",
    )
    locations = fields["alternate_location"]
    sites = locations[0] if locations else {}
    loop = selection["loop_check"]
    choices = {}
    heavy = {"A": [], "B": []}
    receptor, peptide, names = {}, {}, {}
    for i, chain in enumerate(fields["chain_id"]):
        if (
            chain not in heavy
            or fields["group_type"][i] != "amino acid"
            or fields["atom_type"][i] in ("H", "D")
        ):
            continue
        number = int(fields["group_id"][i])
        atom = str(fields["atom_name"][i])
        if i in sites:
            if "A" not in sites[i]["location_id"]:
                continue
            use_b = switch and chain == loop["chain"] and number in loop["positions"]
            choices[i] = loop["location"] if use_b else "A"
        heavy[chain].append(i)
        names[chain, number] = str(fields["group_name"][i])
        if chain == "A" and atom != "CA":
            continue
        nodes = receptor if chain == "A" else peptide
        key = (number, atom)
        if key in nodes:
            raise ValueError(f"ambiguous {chain} node in {path.name}")
        nodes[key] = i

    if switch and not all(
        choices.get(receptor[n, "CA"]) == "B" for n in loop["positions"]
    ):
        raise ValueError("incomplete alternate loop")
    if choices:
        msm.build.solve_atoms_with_alternate_location(
            system, selection=list(choices), location_id=list(choices.values())
        )
    return _Structure(system, receptor, peptide, names, heavy, fields["group_id"])


def _contacts(system, code, heavy, numbers, plan):
    result = bmt.calculate_interface_contacts(
        system,
        participants=heavy,
        source_id=code,
        structure_index=0,
        cutoff=f"{plan['contact']['cutoff_angstrom']} angstrom",
        max_dense_pairs=100000,
    )
    data = result.to_dict()["analyses"]["contacts"]["calculation"]
    counts = Counter((int(numbers[i]), int(numbers[j])) for i, j in data["local_pairs"])
    if data["group_coverage"] != "complete" or len(counts) != len(data["group_pairs"]):
        raise ValueError(f"incomplete contact mapping for {code}")
    return [
        [a, b, count]
        for (a, b), count in sorted(counts.items())
        if a in plan["model"]["pair"]
    ]


def _relative(system, receptor, peptide, model):
    indices = list(receptor.values()) + list(peptide.values())
    network = enm.GaussianNetworkModel(
        system,
        selection=f"atom_index in {indices}",
        cutoff=f"{model['cutoff_angstrom']} angstrom",
        pbc=model["pbc"],
        spring=enm.MultiscaleSpring(
            (f"{model['decay_angstrom']} angstrom",),
            (model["weight"],),
            exponent=model["exponent"],
        ),
    )
    np.testing.assert_array_equal(network.atom_indices, indices)
    tol = model["absolute_tolerance"]
    eigenvalues = network.get_eigenvalues()
    if abs(eigenvalues[0]) > tol or eigenvalues[1] <= tol:
        raise ValueError("expected one GNM zero mode")
    axis = np.arange(len(receptor))
    relative = network.get_relative_fluctuations(nodes=axis, n_modes=model["modes"])
    if peptide:
        reduced = network.reduce(
            axis[::-1], environment_motion=model["environment_motion"]
        )
        np.testing.assert_array_equal(
            reduced.atom_indices, network.atom_indices[axis[::-1]]
        )
        np.testing.assert_allclose(
            relative, reduced.get_relative_fluctuations()[::-1, ::-1], atol=tol, rtol=0
        )
    positions = {key: i for i, key in enumerate(receptor)}
    a, b = (positions[n, "CA"] for n in model["pair"])
    return round(float(relative[a, b]), 10)


def _observations(plan, code, source, common):
    system, receptor, peptide, names, heavy, numbers = source
    model = plan["model"]
    result = {
        "residues": [names["A", n] for n in (320, 330, 372, 332)],
        "peptide_7": names.get(("B", 7)),
        "nodes": [len(receptor), len(peptide)],
        "endpoint_contacts": _contacts(system, code, heavy, numbers, plan)
        if peptide
        else [],
    }
    if not peptide:
        result["free"] = _relative(system, receptor, {}, model)
        return result
    receptors = {"observed": receptor}
    partners = {"observed": peptide}
    if code in plan["panel"]["T-2F"]:
        for sets, nodes, keys in zip(
            (receptors, partners), (receptor, peptide), common, strict=True
        ):
            sets["shared"] = {k: i for k, i in nodes.items() if k in keys}
        result["excluded"] = [
            [n for n, _ in sorted(receptor.keys() - common[0])],
            [f"{n}.{atom}" for n, atom in sorted(peptide.keys() - common[1])],
        ]
    for label, nodes in receptors.items():
        result[label] = {
            "B": _relative(system, nodes, {}, model),
            "C": {k: _relative(system, nodes, p, model) for k, p in partners.items()},
        }
    return result


def measure(plan, structures):
    """Rebuild both coverages from the four independent chain maps."""

    def load(code, switch=False):
        return _source(
            structures / f"{code}.pdb", plan["sha256"][code], plan, switch=switch
        )

    t2f = {code: load(code) for code in plan["panel"]["T-2F"]}
    common = [
        set.intersection(*(set(source.receptor) for source in t2f.values())),
        set.intersection(*(set(source.peptide) for source in t2f.values())),
    ]
    if [len(keys) for keys in common] != plan["selection"]["shared_sizes"]:
        raise ValueError("unexpected T-2F intersection")
    for chain, keys in zip(("A", "B"), common, strict=True):
        for n, _ in keys:
            if chain == "A" and n in plan["model"]["pair"]:
                continue
            if len({source.names[chain, n] for source in t2f.values()}) != 1:
                raise ValueError("unexpected substitution on shared nodes")
    rows = {
        code: _observations(plan, code, t2f.get(code) or load(code), common)
        for code in plan["sha256"]
    }
    code = plan["selection"]["loop_check"]["code"]
    alternate = load(code, True)
    primary = t2f[code]
    if (
        alternate.receptor != primary.receptor
        or alternate.peptide != primary.peptide
        or alternate.names != primary.names
        or alternate.heavy != primary.heavy
    ):
        raise ValueError("loop perturbation changed node identities")
    return {"structures": rows, "loop_B": _observations(plan, code, alternate, common)}
