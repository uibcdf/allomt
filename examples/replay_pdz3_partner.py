"""Separate PDZ3 affinity cycles, receptor geometry and mobile peptide effects (#43)."""

import argparse
import json
from hashlib import sha256
from itertools import product
from math import fsum, isclose, isfinite, log
from pathlib import Path

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PLAN_SHA = "ada31b81b6eab309a07e5288b0d1e04adb2fe2a4c8880f45d619020c468a1eb6"
_OBS_SHA = "be0b32757feb484e6fa6c6bea74c6255ff90b85418b962157da2f8e830c6dfed"
_COVERAGE = ("observed", "shared")
_VARIANTS = ("WT", "G330T", "H372A", "G330T/H372A")
_LIGANDS = ("CRIPT", "T-2F")


def _pinned(kind, digest):
    data = (_DATA / f"pdz3_partner_{kind}.json").read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"unexpected PDZ3 {kind}")
    return json.loads(data)


def _contrast(values):
    wt, first, second, double = values
    return fsum((double, -first, -second, wt))


def _log_cycle(measurements):
    # Push positive and negative terms in opposite directions.
    return [
        _contrast(
            log(x + side * sign * dx)
            for (x, dx), sign in zip(measurements, (1, -1, -1, 1), strict=True)
        )
        for side in (0, -1, 1)
    ]


def _affinities(assay):
    if assay["unit"] != "micromolar":
        raise ValueError("expected Kd in micromolar")
    kd = {}
    for variant, ligand, value, error in assay["rows"]:
        if (variant, ligand) in kd or not (0 <= error < value and isfinite(value)):
            raise ValueError("duplicate or invalid affinity")
        kd[variant, ligand] = (value, error)
    if kd.keys() != set(product(_VARIANTS, _LIGANDS)):
        raise ValueError("expected both complete affinity cycles")

    cycles = {
        ligand: _log_cycle([kd[v, ligand] for v in _VARIANTS]) for ligand in _LIGANDS
    }
    c, t = (cycles[k] for k in _LIGANDS)
    return {
        "source": assay["source"],
        "Kd_T2F_over_CRIPT": {
            v: kd[v, "T-2F"][0] / kd[v, "CRIPT"][0] for v in _VARIANTS
        },
        "columns": ["estimate", "sensitivity_min", "sensitivity_max"],
        "D_ln_Kd": cycles,
        "D_ln_ratio": [t[0] - c[0], t[1] - c[2], t[2] - c[1]],
        "uncertainty": assay["uncertainty"],
    }


def _validate(plan, data):
    rows = data["structures"]
    panel = plan["panel"]
    codes = [code for group in panel.values() for code in group if code]
    if (
        tuple(plan["variants"]) != _VARIANTS
        or len(set(codes)) != len(codes)
        or set(codes) != rows.keys()
        or rows.keys() != plan["sha256"].keys()
    ):
        raise ValueError("incomplete or duplicated PDZ3 panel")
    loop_code = plan["selection"]["loop_check"]["code"]
    alt = data["loop_B"]
    if any(
        alt[k] != rows[loop_code][k]
        for k in ("nodes", "excluded", "residues", "peptide_7")
    ):
        raise ValueError("loop comparison changed the map")
    for ligand, group in panel.items():
        expected = {"free": None, "CRIPT": "THR", "T-2F": "PHE"}[ligand]
        for code, variant in zip(group, _VARIANTS, strict=True):
            if code is None:
                continue
            names = [
                "SER",
                "THR" if "G330T" in variant else "GLY",
                "ALA" if "H372A" in variant else "HIS",
                "ASP",
            ]
            row = rows[code]
            if row["residues"] != names or row["peptide_7"] != expected:
                raise ValueError(f"wrong receptor or peptide for {code}")
            if ligand == "free":
                if row["nodes"][1] or row["endpoint_contacts"] or not row["free"] > 0:
                    raise ValueError("expected an independent free receptor")
                continue
            if ligand == "T-2F":
                sizes = [
                    n - len(set(drop))
                    for n, drop in zip(row["nodes"], row["excluded"], strict=True)
                ]
                if sizes != plan["selection"]["shared_sizes"]:
                    raise ValueError("inconsistent shared coverage")
            for sample in (row, alt) if code == loop_code else (row,):
                if any(
                    i not in plan["model"]["pair"] or not 1 <= j <= 9 or count <= 0
                    for i, j, count in sample["endpoint_contacts"]
                ):
                    raise ValueError("invalid reporter contact")
                maps = _COVERAGE if ligand == "T-2F" else ("observed",)
                for r, p in product(maps, repeat=2):
                    base = sample[r]["B"]
                    full = sample[r]["C"][p]
                    if not (
                        isfinite(base)
                        and 0 < full <= base + plan["model"]["absolute_tolerance"]
                    ):
                        raise ValueError("invalid relative fluctuations")


def _terms(pairs):
    """Subtract the receptor baseline before taking the mutation contrast."""
    base, full = zip(*pairs, strict=True)
    return {
        "D(B)": _contrast(base),
        "D(C)": _contrast(full),
        "D(C-B)": _contrast(c - b for b, c in pairs),
    }


def _comparison(rows, codes):
    cells = {}
    for r, p in product(_COVERAGE, repeat=2):
        pairs = [(rows[code][r]["B"], rows[code][r]["C"][p]) for code in codes]
        cells[r, p] = _terms(pairs)
    observed = cells["observed", "observed"]
    peptide = cells["observed", "shared"]
    receptor = cells["shared", "observed"]
    both = cells["shared", "shared"]
    return {
        "peptide_matching_shift_in_C": {
            code: rows[code]["observed"]["C"]["shared"]
            - rows[code]["observed"]["C"]["observed"]
            for code in codes
        },
        "cycles": [
            {"receptor": r, "peptide": p, **terms} for (r, p), terms in cells.items()
        ],
        "coverage_effects": {
            term: {
                "receptor_only": receptor[term] - observed[term],
                "peptide_only": peptide[term] - observed[term],
                "interaction": _contrast(
                    row[term] for row in (observed, receptor, peptide, both)
                ),
            }
            for term in observed
        },
    }


def _direction(values, tolerance):
    if min(values) > tolerance:
        return "positive"
    if max(values) < -tolerance:
        return "negative"
    return "unresolved"


def _score(plan, data):
    _validate(plan, data)
    rows = data["structures"]
    panel = plan["panel"]
    missing = {
        k: [v for v, code in zip(_VARIANTS, codes, strict=True) if code is None]
        for k, codes in panel.items()
    }
    codes = panel["T-2F"]
    loop = plan["selection"]["loop_check"]
    alternate = {**rows, loop["code"]: data["loop_B"]}
    comparisons = {
        "loop_A": _comparison(rows, codes),
        "loop_B": _comparison(alternate, codes),
    }
    tol = plan["model"]["absolute_tolerance"]
    stable = {
        term: _direction(
            [row[term] for study in comparisons.values() for row in study["cycles"]],
            tol,
        )
        for term in ("D(B)", "D(C)", "D(C-B)")
    }
    observed = {}
    for code, row in rows.items():
        if "observed" in row:
            base, full = row["observed"]["B"], row["observed"]["C"]["observed"]
            observed[code] = {
                "B": base,
                "C": full,
                "C-B": full - base,
                "contacting_endpoints": sorted(
                    {i for i, _, _ in row["endpoint_contacts"]}
                ),
            }
    return {
        "protocol_sha256": _PLAN_SHA,
        "observations_sha256": _OBS_SHA,
        "variants": plan["variants"],
        "panel": panel,
        "missing_structures": missing,
        "affinity": _affinities(plan["assay"]),
        "mechanics": {
            "model": plan["model"],
            "contact": plan["contact"],
            "observed": observed,
            "free_cycle": None,
            "CRIPT_cycle": None,
            "T-2F": comparisons,
            "direction_across_all_choices": stable,
        },
        "provider_quartet_reference": {
            label: _terms([(ref[k]["B"], ref[k]["C"]) for k in codes])
            for label, ref in data["quartet_reference"].items()
        },
        "independent_remote_support": None,
        "scope": plan["interpretation"],
    }


def _verify(expected, measured, tol):
    """Compare identities exactly and allow numerical drift in R only."""
    if isinstance(expected, dict) and expected.keys() == measured.keys():
        for key, value in expected.items():
            _verify(value, measured[key], tol)
        return
    if isinstance(expected, float):
        if isclose(expected, measured, rel_tol=0, abs_tol=tol):
            return
    elif measured == expected:
        return
    raise ValueError("PDZ3 identities, contacts or fluctuations changed")


def run(*, structures=None):
    """Score the frozen observations and optionally check all nine PDB files."""
    plan = _pinned("protocol", _PLAN_SHA)
    data = _pinned("observations", _OBS_SHA)
    if structures is not None:
        from _pdz3_partner import measure

        _verify(
            {k: data[k] for k in ("structures", "loop_B")},
            measure(plan, structures),
            plan["model"]["absolute_tolerance"],
        )
    return _score(plan, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--structures",
        type=Path,
        help="Verify the nine local PDB files with the study providers",
    )
    args = parser.parse_args()
    result = run(structures=args.structures)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write("\n")
