"""Check paired-cycle eligibility using only LacI acquisition metadata."""

import argparse
import csv
import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

EXPECTED_SHA256 = "69bb8960329ae7a40e36f61f7df931a68c417214a9519b18ba10682ae5d96aa9"


def coverage(path):
    """Freeze O2/260/0 and 1000 uM; require all four constructs on one date.

    Inspect no fold-change values. A missing four-arm date is an eligibility
    gap, not a zero epistasis estimate. Date remains only a candidate independent
    unit: shared controls and batch definitions need their own declaration.
    """
    digest = sha256(path.read_bytes()).hexdigest()
    if digest != EXPECTED_SHA256:
        raise ValueError("LacI input does not match the pinned published table")
    doses = defaultdict(set)
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if (
                row["operator"] == "O2"
                and float(row["repressors"]) == 260
                and float(row["IPTGuM"]) in (0, 1000)
            ):
                doses[(row["mutant"], row["date"])].add(float(row["IPTGuM"]))
    complete = defaultdict(set)
    for (mutant, date), values in doses.items():
        if values == {0, 1000}:
            complete[mutant].add(date)
    cycles = []
    for double in sorted(m for m in complete if "-" in m):
        first, second = double.split("-")
        names = ("wt", first, second, double)
        dates = set.intersection(*(complete[m] for m in names))
        cycles.append(
            {
                "double": double,
                "complete_dates_by_construct": {m: sorted(complete[m]) for m in names},
                "matched_dates": sorted(dates),
            }
        )
    return {
        "kind": "metadata eligibility; no functional outcomes analyzed",
        "source_doi": "10.1073/pnas.1907869116",
        "archive_doi": "10.5281/zenodo.2721798",
        "input_sha256": digest,
        "protocol": {
            "operator": "O2",
            "repressors": 260,
            "IPTG_micromolar": [0, 1000],
            "block": "exact acquisition date shared by WT, both singles and double",
            "selection": "all two-substitution constructs; no outcome-based filter",
        },
        "cycles": cycles,
        "eligible_cycles": sum(bool(c["matched_dates"]) for c in cycles),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with args.output.open("x") as stream:
        json.dump(coverage(args.table), stream, indent=2, allow_nan=False)
        stream.write("\n")
