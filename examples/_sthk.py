"""Measure the native reporter environments for the SthK eligibility study."""

from collections import Counter
from hashlib import sha256

import molsysmt as msm
import numpy as np
from _partner_mechanics import Structure, contacts, distances, network


def _load(path, code, entry, alt):
    if sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
        raise ValueError(f"unexpected PDB file for {code}")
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
    sites = fields["alternate_location"]
    if sites and sites[0]:
        if code != "1AKE" or any(
            alt not in site["location_id"] or fields["chain_id"][i] != "A"
            for i, site in sites[0].items()
        ):
            raise ValueError("unresolved alternate location")
        msm.build.solve_atoms_with_alternate_location(
            system, selection=list(sites[0]), location_id=alt
        )
    elif alt:
        raise ValueError("missing 1AKE alternatives")
    return system, fields


def _atoms(plan, entry, fields):
    chains = entry["chains"]
    residues = plan["systems"][entry["system"]]["residues"]
    reporters = {chain: {n: [] for n in residues} for chain in chains}
    ligands = {}
    for i, chain in enumerate(fields["chain_id"]):
        if fields["atom_type"][i] in ("H", "D"):
            continue
        group = fields["group_name"][i]
        n = str(fields["group_id"][i])
        if group in plan["heavy_atoms"]:
            if group != entry["ligand"]:
                raise ValueError("unexpected intervention")
            ligands.setdefault(str(chain), []).append(i)
        if fields["group_type"][i] == "amino acid" and n in residues:
            if group != residues[n] or chain not in chains:
                raise ValueError("unexpected reporter identity")
            reporters[chain][n].append(i)

    ligand = entry["ligand"]
    if ligand:
        expected = "B" if ligand == "GLC" else chains
        if set(ligands) != set(expected):
            raise ValueError("missing or unexpected ligand chain")
        for atoms in ligands.values():
            labels = {(fields["group_id"][i], fields["atom_name"][i]) for i in atoms}
            if len(atoms) != plan["heavy_atoms"][ligand] or len(labels) != len(atoms):
                raise ValueError("incomplete or ambiguous ligand")
    return reporters, ligands


def _chain(plan, code, system, fields, chain, sites, partner):
    """Keep partial coverage explicit even when the other anchor is direct."""
    anchors = {}
    for n, atoms in sites.items():
        if atoms:
            ca = [i for i in atoms if fields["atom_name"][i] == "CA"]
            if len(ca) != 1:
                raise ValueError("ambiguous reporter anchor")
            anchors[n] = ca[0]

    if not partner:
        return {n: len(atoms) for n, atoms in sites.items()}

    heavy = {
        "receptor": sorted(i for atoms in sites.values() for i in atoms),
        "partner": sorted(partner),
    }
    backbone = {
        i: i
        for i, name in enumerate(fields["atom_name"])
        if name == "CA"
        and fields["chain_id"][i] == chain
        and fields["group_type"][i] == "amino acid"
    }
    source = Structure(code, system, fields, heavy, backbone, {})
    pairs = contacts(source, "receptor", "partner", plan["contacts"])
    counts = Counter(str(n) for n, _ in pairs)
    # The vectorized ANM chooses direct edges pairwise. No mode calculation
    # or reconstructed protein is needed to check this submatrix.
    model = {"engine": "vectorized", "pbc": False}
    edges = []
    for cutoff in plan["cutoffs"]:
        net = network(source, partner, cutoff, model)
        edges.append(net.contacts[: len(backbone), len(backbone) :])
    result = {}
    for n, atoms in sites.items():
        if not atoms:
            result[n] = None
            continue
        matrix = distances(source, atoms, heavy["partner"])
        if int(np.count_nonzero(matrix <= plan["contacts"])) != counts[n]:
            raise ValueError("inconsistent heavy-atom contact count")
        ca = matrix[atoms.index(anchors[n])]
        row = list(backbone).index(anchors[n])
        springs = []
        for limit, block in zip(plan["cutoffs"], edges, strict=True):
            np.testing.assert_array_equal(block[row], ca <= limit)
            springs.append(int(block[row].sum()))
        closest = float(matrix.min())
        result[n] = [
            len(atoms),
            round(float(ca.min()), 6),
            round(closest, 6),
            counts[n],
            springs,
        ]
    return result


def measure(plan, structures):
    """Rebuild the fixed-angstrom record from the pinned first models."""
    if plan["unit"] != "angstrom":
        raise ValueError("unexpected distance unit")
    observations = {}
    for code, entry in plan["structures"].items():
        rows = observations[code] = {}
        for alt in ("A", "B") if code == "1AKE" else ("",):
            system, fields = _load(structures / f"{code}.pdb", code, entry, alt)
            reporters, ligands = _atoms(plan, entry, fields)
            for chain, sites in reporters.items():
                if alt == "B" and chain != "A":
                    continue
                key = f"{chain}.{alt}" if alt and chain == "A" else chain
                if entry["scope"] == "tetramer" or entry["ligand"] == "GLC":
                    partner = [i for atoms in ligands.values() for i in atoms]
                else:
                    partner = ligands.get(chain, [])
                rows[key] = _chain(plan, code, system, fields, chain, sites, partner)
    return {"unit": "angstrom", "structures": observations}
