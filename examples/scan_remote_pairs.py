"""Count remote pairs that could distinguish ligand models in HiSiaP and SBD2."""

import argparse
import csv
import gzip
import json
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb, isfinite, sqrt
from pathlib import Path

_DATA = Path(__file__).resolve().parents[1] / "devguide/validation"
_PLAN = "fd95096e4bcb2c0803a2bbbe358ca19f2f5f5c60acaa28a31e2bdae155aa7144"
_RECORD = "f524ebc653fec3970c7294af9f4ef875c959c258bc6707dca3152d72e33d1960"

_COLUMNS = (
    "system",
    "last",
    "location",
    "site_i",
    "site_j",
    "cutoff",
    "distance_unit",
    "variance_unit",
    "B",
    "I",
    "C",
)


def _load(name, digest):
    raw = (_DATA / f"{name}.json").read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"unexpected {name}")
    return json.loads(raw)


def _inputs():
    study = _load("remote_pairs_protocol", _PLAN)
    plan = _load("remote_reporters_protocol", study["source_protocol_sha256"])
    previous = _load("remote_reporters_mechanics", study["source_mechanics_sha256"])
    if (
        plan["distance_unit"] != previous["distance_unit"]
        or plan["distance_unit"] != "angstrom"
        or plan["model"]["unit"] != previous["unit"]
        or previous["unit"] != "dimensionless"
    ):
        raise ValueError("inconsistent protocol units")
    return plan, previous


def _read_table(path):
    with gzip.open(path, "rt", encoding="ascii", newline="") as stream:
        rows = csv.reader(stream)
        if next(rows, None) != list(_COLUMNS):
            raise ValueError("unexpected projection table columns")
        for name, last, alt, i, j, cutoff, length, unit, b, r, c in rows:
            yield (
                name,
                int(last),
                alt,
                int(i),
                int(j),
                int(cutoff),
                length,
                unit,
                float(b),
                float(r),
                float(c),
            )


def _write_table(path, rows):
    with gzip.open(path, "xt", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(_COLUMNS)
        writer.writerows(rows)


def _sites(spec, reference, last):
    blocked = {
        n
        for row in reference["geometry"].values()
        for n in row["contacts"] + row["springs"]
    }
    return sorted(set(range(spec["first"], last + 1)) - blocked)


def _factors(row, expected):
    if row is None or row[:6] != expected:
        raise ValueError("missing or misordered coordinate, pair or cutoff")
    if row[6:8] != ("angstrom", "dimensionless"):
        raise ValueError("unexpected projection units")
    b, i, c = row[8:]
    if not all(isfinite(x) and 0 < x <= b + 1e-8 for x in (b, i, c)):
        raise ValueError("invalid fixed-coordinate variances")
    # The unoccupied denominator cancels in each width comparison.
    return sqrt(max(c / i, i / c)), sqrt(max(c / b, b / c))


def _summarize(rows, cutoffs, margin):
    """Preserve joint threshold counts and the maximizing pair for each bound."""
    patterns = Counter()
    peaks = {}
    for pair, values in rows.items():
        hits = tuple(
            tuple(k for k, v in zip(cutoffs, axis, strict=True) if v >= margin)
            for axis in zip(*values, strict=True)
        )
        patterns[hits] += 1
        # Minimize *within the same pair* before maximizing over pairs.
        across = tuple(min(axis) for axis in zip(*values, strict=True))
        for label, (i, b) in zip(
            [*map(str, cutoffs), "both"], [*values, across], strict=True
        ):
            best = peaks.setdefault(label, {})
            for key, x in (("I", i), ("B", b), ("joint", min(i, b))):
                if key not in best or x > best[key][0]:
                    best[key] = [x, list(pair)]
    return {
        "patterns": [
            {"I": list(i), "B": list(b), "count": n}
            for (i, b), n in sorted(patterns.items())
        ],
        "peaks": peaks,
    }


def _measurements(plan, previous, rows):
    """Read every expected pair in each map. Align common pairs by author IDs."""
    rows = iter(rows)
    model = plan["model"]
    cutoffs = model["cutoffs_angstrom"]
    margin = plan["decision"]["min_gain_factor"]
    records = {}
    for name, spec in plan["systems"].items():
        reference = previous["systems"][name]
        maps = records[name] = {}
        common = {}
        shortest = min(end for _, end in spec["references"])
        for last in dict.fromkeys(end for _, end in spec["references"]):
            sites = _sites(spec, reference, last)
            for alt in plan["locations"]:
                current = {}
                for i, j in combinations(sites, 2):
                    scores = [
                        _factors(next(rows, None), (name, last, alt, i, j, k))
                        for k in cutoffs
                    ]
                    current[i, j] = scores
                    if j <= shortest:
                        old = common.get((i, j), scores)
                        common[i, j] = [
                            (min(x, u), min(y, v))
                            for (x, y), (u, v) in zip(old, scores, strict=True)
                        ]
                maps[f"{last}.{alt}"] = _summarize(current, cutoffs, margin)
        maps["common"] = _summarize(common, cutoffs, margin)
    if next(rows, None) is not None:
        raise ValueError("unexpected extra projection")
    return {"unit": "dimensionless", "distance_unit": "angstrom", "systems": records}


def _counts(entry, sites, cutoffs, margin):
    """Recover intersections from joint counts, never from the marginal totals."""
    total = comb(len(sites), 2)
    patterns = entry["patterns"]
    if sum(p["count"] for p in patterns) != total or any(
        p["count"] <= 0 or not set(p["I"] + p["B"]) <= set(cutoffs) for p in patterns
    ):
        raise ValueError("incomplete pair population")
    counts = {}
    for label, required in [*((str(k), {k}) for k in cutoffs), ("both", set(cutoffs))]:
        by_role = counts[label] = {}
        for role in ("I", "B", "joint"):
            baselines = ("I", "B") if role == "joint" else (role,)
            count = sum(
                p["count"]
                for p in patterns
                if all(required <= set(p[b]) for b in baselines)
            )
            peak, (i, j) = entry["peaks"][label][role]
            if not (
                i < j
                and i in sites
                and j in sites
                and isfinite(peak)
                and peak >= 1
                and (peak >= margin) == bool(count)
            ):
                raise ValueError("inconsistent maximum or witness")
            by_role[role] = count
    return {
        "sites": len(sites),
        "pairs": total,
        "counts": counts,
        "joint_fraction": counts["both"]["joint"] / total,
        "maxima": entry["peaks"],
    }


def _report(plan, previous, record):
    if record["unit"] != "dimensionless" or record["distance_unit"] != "angstrom":
        raise ValueError("unexpected summary units")
    cutoffs = plan["model"]["cutoffs_angstrom"]
    margin = plan["decision"]["min_gain_factor"]
    systems = {}
    for name, spec in plan["systems"].items():
        reference = previous["systems"][name]
        spans = list(dict.fromkeys(end for _, end in spec["references"]))
        expected = {f"{end}.{alt}": end for end in spans for alt in plan["locations"]}
        expected["common"] = min(spans)
        data = record["systems"][name]
        if data.keys() != expected.keys():
            raise ValueError("missing coordinate comparison")
        maps = {
            key: _counts(data[key], _sites(spec, reference, end), cutoffs, margin)
            for key, end in expected.items()
        }
        primary = f"{spec['last']}.A"
        systems[name] = {
            "primary": primary,
            "outside_common_span": maps[primary]["pairs"] - maps["common"]["pairs"],
            "maps": maps,
        }
    return {
        "protocol_sha256": _PLAN,
        "summary_sha256": _RECORD,
        "distance_unit": record["distance_unit"],
        "unit": record["unit"],
        "min_gain_factor": margin,
        "systems": systems,
        "experimental_values_used": False,
    }


def run(*, structures=None, table=None, write_table=None):
    """Replay the compact counts or verify them against the CSV or structures."""
    if (structures is not None and table is not None) or (
        write_table is not None and structures is None
    ):
        raise ValueError("use one source and write a table only from structures")
    plan, previous = _inputs()
    record = _load("remote_pairs_summary", _RECORD)
    if structures is not None:
        from _remote_pairs import measure

        rows = measure(plan, previous, structures)
        if write_table is not None:
            _write_table(write_table, rows)
            rows = _read_table(write_table)
    elif table is not None:
        with gzip.open(table, "rb") as stream:
            digest = sha256()
            for block in iter(lambda: stream.read(1 << 20), b""):
                digest.update(block)
        if digest.hexdigest() != record["csv_sha256"]:
            raise ValueError("unexpected projection table")
        rows = _read_table(table)
    if structures is not None or table is not None:
        rebuilt = _measurements(plan, previous, rows)
        if rebuilt != {k: v for k, v in record.items() if k != "csv_sha256"}:
            raise ValueError("remote pair summary differs from measurements")
    return _report(plan, previous, record)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    source = parser.add_mutually_exclusive_group()
    source.add_argument(
        "--table", type=Path, help="Verify the retained CSV.gz projections"
    )
    source.add_argument(
        "--structures", type=Path, help="Rebuild from the four PDB files"
    )
    parser.add_argument(
        "--write-table",
        type=Path,
        help="Save new CSV.gz projections when using --structures",
    )
    args = parser.parse_args()
    result = run(
        structures=args.structures, table=args.table, write_table=args.write_table
    )
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        stream.write("\n")
