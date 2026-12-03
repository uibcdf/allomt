"""Receiving check for ElastNetMT pocket rankings on the fixed 3LKF cohort."""

import os
from pathlib import Path
from runpy import run_path

import pytest


def test_3lkf_receives_essa_and_essa2_rankings():
    workspace = os.environ.get("ALLOMT_3LKF_WORKSPACE")
    if not workspace:
        pytest.skip("Set ALLOMT_3LKF_WORKSPACE to the sibling source workspace")

    root = Path(workspace).expanduser().resolve()
    replay = root / "elastnetmt/devtools/pocket_handoff_reference.py"
    fixture = root / "topomt/topomt/data/fpocket4/sample"
    pdb = fixture / "3LKF.pdb"
    output = fixture / "3LKF_out"
    for path in (replay, pdb, output / "3LKF_info.txt"):
        if not path.is_file():
            pytest.fail(f"Missing input for the 3LKF receiving check: {path}")

    compare = run_path(str(replay))["compare"]
    result = compare(pdb, output)

    assert result["source"] == (
        "3LKF:sha256:a93ea31a4001fcd66bf4f3ada9b4038a7d8ac9d944c2b4f2f3ec9398eaa6403c"
    )
    assert result["network_nodes"] == 292
    assert result["pockets"] == 7
    assert result["essa_targets"] == 76
    assert tuple(result["essa2_targets"]) == (156, 168, 248, 253, 274)
    assert result["essa2_missing_groups_by_pocket"] == {
        "POC-1": 9,
        "POC-2": 18,
        "POC-3": 12,
        "POC-4": 7,
        "POC-5": 12,
        "POC-6": 7,
        "POC-7": 11,
    }
    assert result["rank_order_received_by_allomt"] == {
        "ESSA": {
            "maximum": ("POC-3", "POC-2", "POC-5", "POC-1"),
            "median": ("POC-3", "POC-5", "POC-2", "POC-1"),
        },
        "ESSA2": {
            "maximum": ("POC-1", "POC-4"),
            "median": ("POC-1", "POC-4"),
        },
    }
