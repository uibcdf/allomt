"""Screen SthK reporter geometry without loading experimental outcomes."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from math import isfinite
from pathlib import Path

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PLAN = "f896163baf93161e56c4b8a589b0f5bc0d15124261cad0a056c3d92a54019754"
_OBSERVATIONS = "05de910b262242202d71af8840f677fa950448d3608cb9e8e6d59401c7435137"


def _read(name, expected):
    raw = (_DATA / f"sthk_{name}.json").read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"unexpected SthK {name}")
    return json.loads(raw)


def _endpoint(value, plan):
    if value is None:
        return None
    atoms, ca, closest, contacts, springs = value
    if not (
        atoms > 0
        and 0 < closest <= ca
        and isfinite(ca)
        and contacts >= 0
        and (contacts > 0) == (closest <= plan["contacts"])
        and springs == sorted(springs)
        and all(
            n >= 0 and (n > 0) == (ca <= limit)
            for n, limit in zip(springs, plan["cutoffs"], strict=True)
        )
    ):
        raise ValueError("inconsistent reporter measurements")
    return {
        "ca_min": ca,
        "heavy_min": closest,
        "contacts": contacts,
        "springs": springs,
    }


def _decision(first, second, index, *, complete):
    # An observed edge suffices to exclude a pair even if the second
    # endpoint or other symmetry copies were absent from the file.
    for site in (first, second):
        if site and (site["contacts"] or site["springs"][index]):
            return "direct"
    if first is None or second is None or not complete:
        return "unresolved"
    return "clear"


def _pairs(rows, pair, scope, index):
    first, second = map(str, pair)
    same, other = Counter(), Counter()
    for copy, sites in rows.items():
        donor = sites[first]
        same[_decision(donor, sites[second], index, complete=scope != "subunit")] += 1
        if scope == "tetramer":
            for neighbour, adjacent in rows.items():
                if neighbour != copy:
                    other[_decision(donor, adjacent[second], index, complete=True)] += 1
        elif scope == "subunit":
            # A and B seed distinct crystallographic assemblies. Do not
            # create a fictitious intersubunit distance between the seeds.
            other[_decision(donor, None, index, complete=False)] += 1
    return (
        {"intra": dict(same), "inter": dict(other)} if other else {"intra": dict(same)}
    )


def _screen(plan, observations):
    if plan["unit"] != "angstrom" or observations["unit"] != plan["unit"]:
        raise ValueError("unexpected distance unit")
    sources = observations["structures"]
    if sources.keys() != plan["structures"].keys():
        raise ValueError("incomplete structure panel")
    references, bound, candidates = {}, {}, []
    for code, entry in plan["structures"].items():
        system = entry["system"]
        info = plan["systems"][system]
        copies = sources[code]
        expected = {"A.A", "A.B", "B"} if code == "1AKE" else set(entry["chains"])
        if copies.keys() != expected or any(
            sites.keys() != info["residues"].keys() for sites in copies.values()
        ):
            raise ValueError("incomplete reporter map")
        if code in info["reference"]:
            if entry["ligand"] is not None:
                raise ValueError("occupied reference")
            references[code] = {
                chain: [int(n) for n, count in sites.items() if not count]
                for chain, sites in copies.items()
            }
            continue

        rows = {
            chain: {n: _endpoint(value, plan) for n, value in sites.items()}
            for chain, sites in copies.items()
        }
        results = []
        for pair in info["reporters"]:
            decisions = {
                str(cutoff): _pairs(rows, pair, entry["scope"], i)
                for i, cutoff in enumerate(plan["cutoffs"])
            }
            results.append({"positions": pair, "by_cutoff": decisions})
            if system != "MBP" and entry["ligand"] == info["intervention"]:
                for geometry in next(iter(decisions.values())):
                    if all(
                        set(row[geometry]) == {"clear"} for row in decisions.values()
                    ):
                        candidates.append([code, pair, geometry])
        bound[code] = {
            "system": system,
            "ligand": entry["ligand"],
            "scope": entry["scope"],
            "sites": rows,
            "reporters": results,
        }
    return {
        "protocol_sha256": _PLAN,
        "observations_sha256": _OBSERVATIONS,
        "unit": plan["unit"],
        "contact_cutoff": plan["contacts"],
        "spring_cutoffs": plan["cutoffs"],
        "missing_reference_sites": references,
        "bound": bound,
        "new_pairs_clear_in_bound_copies": candidates,
    }


def run(*, structures=None):
    """Replay the coordinate screen, optionally verifying all deposited models."""
    plan = _read("protocol", _PLAN)
    data = _read("observations", _OBSERVATIONS)
    if structures is not None:
        from _sthk import measure

        if measure(plan, structures) != data:
            raise ValueError("coordinate replay differs from recorded observations")
    return _screen(plan, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures", type=Path, help="Verify the 16 pinned PDB files"
    )
    args = parser.parse_args()
    result = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write("\n")
