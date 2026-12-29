"""Controls and deposited observations for devguide/pdz2_sampling.md."""

import csv
import hashlib
import os
from pathlib import Path
from statistics import fmean
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "devguide/validation/pdz2_sampling"


@pytest.fixture
def case(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "examples"))
    import replay_pdz2_sampling

    return replay_pdz2_sampling


@pytest.fixture
def frames(case):
    import _pdz2_trajectory

    return _pdz2_trajectory


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_recover_runs_from_resets_and_reject_ambiguous_clocks(frames):
    clock = list(range(100510, 1000011, 500))
    times = clock * 10
    assert frames.segments(times, "picosecond") == [
        (i * 1800, (i + 1) * 1800) for i in range(10)
    ]
    with pytest.raises(ValueError, match="picosecond"):
        frames.segments(times, "nanosecond")
    # Same total size, no reset. Also reject an extra reset within a run.
    with pytest.raises(ValueError, match="resets"):
        frames.segments(range(100510, 9100510, 500), "picosecond")
    changed = times.copy()
    changed[45] = changed[43]
    with pytest.raises(ValueError, match="resets"):
        frames.segments(changed, "picosecond")
    # Nine resets alone cannot certify length, phase or cadence.
    for invalid in (times[:-1], times[:1800] + times[1801:], [t + 10 for t in times]):
        with pytest.raises(ValueError, match="clock"):
            frames.segments(invalid, "picosecond")
    for replacement in (times[43], times[44] + 5, float("nan")):
        changed = times.copy()
        changed[44] = replacement
        with pytest.raises(ValueError, match="clock"):
            frames.segments(changed, "picosecond")


def test_reporters_follow_atom_identity_and_exclude_the_peptide(frames):
    names = ["ALA"] * 96
    names[8], names[37], names[71] = "VAL", "LYS", "LYS"
    ca = [(i, 5 * i + 1) for i in range(111)]
    nz = [(71, 358), (37, 188)]

    def mapped(sequence, ca=ca, nz=nz, peptide=True):
        return frames.domain_nodes(
            sequence,
            range(1, len(sequence) + 1),
            ca,
            nz,
            reference=names,
            peptide=peptide,
        )

    bound = names + frames.PEPTIDE
    nodes = mapped(bound)
    assert nodes == mapped(names, ca[:96], peptide=False)
    assert nodes == [5 * i + 1 for i in range(96)] + [188, 358]
    with pytest.raises(ValueError, match="sequence"):
        mapped(["SER"] + bound[1:])
    with pytest.raises(ValueError, match="sequence"):
        mapped(bound, peptide=False)
    with pytest.raises(ValueError, match="C-alpha"):
        mapped(bound, ca[1:])
    for wrong_nz in (nz[1:], nz + [nz[0]]):
        with pytest.raises(ValueError, match="NZ"):
            mapped(bound, nz=wrong_nz)


def test_digest_checked_before_processing(case, tmp_path):
    (tmp_path / "md-trajectories.zip").write_bytes(b"changed")
    with pytest.raises(ValueError, match="digest"):
        case.replay(tmp_path, tmp_path)


@pytest.mark.parametrize(
    "field,value",
    [
        ("last_frame", "1800"),
        ("first_ps", "100000"),
        ("block_1_angstrom", "nan"),
        ("block_4_angstrom", "0"),
        ("min_step_angstrom", "0.2"),
        ("max_step_angstrom", "65"),
        ("max_reach_angstrom", "80"),
        ("system", "unknown"),
    ],
)
def test_summary_rejects_inconsistent_runs(case, field, value):
    rows = read(EVIDENCE / "runs.csv")
    rows[0][field] = value
    with pytest.raises(ValueError):
        list(case.summarize(rows))


def test_complete_run_coverage_and_independent_omissions(case):
    rows = read(EVIDENCE / "runs.csv")
    assert len(rows) == 80
    with pytest.raises(ValueError, match="duplicate"):
        list(case.summarize(rows + rows[:1]))
    with pytest.raises(ValueError, match="both reporters"):
        list(case.summarize(rows[:-1]))
    # The same high run number in each arm. Paired removal would give 100% ties.
    for row in rows:
        row.update(min_angstrom="10", max_angstrom="19")
        for field in case.BLOCKS:
            row[field] = "19" if row["run"] == "1" else "10"
    for result in case.summarize(reversed(rows)):
        assert float(result["delta_angstrom"]) == 0
        assert result["omit_positive"] == result["omit_negative"] == 9
        assert float(result["omit_min_angstrom"]) == -1
        assert float(result["omit_max_angstrom"]) == 1


def test_recorded_signs_and_unstable_nz_contrast(case):
    rows = read(EVIDENCE / "runs.csv")
    results = list(case.summarize(reversed(rows)))
    assert [{k: str(v) for k, v in r.items()} for r in results] == read(
        EVIDENCE / "contrasts.csv"
    )
    assert [
        (r["start"], r["reporter"], r["omit_positive"], r["omit_negative"])
        for r in results
    ] == [
        ("crystal", "CA", 0, 100),
        ("crystal", "NZ", 90, 10),
        ("NMR", "CA", 0, 100),
        ("NMR", "NZ", 100, 0),
    ]
    crystal_nz = results[1]
    assert (
        float(crystal_nz["first_half_angstrom"])
        < 0
        < float(crystal_nz["second_half_angstrom"])
    )
    blocks = case.read_blocks(rows)
    run = blocks["pdz2-pep", "NZ", 2]
    assert fmean(run[3:]) - fmean(run[:3]) == pytest.approx(3.000028, abs=1e-6)
    # All ten negative contrasts omit this run in the peptide arm.
    free, bound = (
        [fmean(blocks[system, "NZ", i]) for i in range(1, 11)]
        for system in ("pdz2-apo", "pdz2-pep")
    )
    assert (sum(bound) - bound[1]) / 9 - fmean(free) == pytest.approx(
        -0.06614, abs=5e-6
    )
    assert {
        (i, j)
        for i, x in enumerate(free, 1)
        for j, y in enumerate(bound, 1)
        if sum(bound) - y < sum(free) - x
    } == {(i, 2) for i in range(1, 11)}
    # Compare with #69 once per model, without counting repeated settings.
    nmr = read(EVIDENCE.parent / "conformer_stiffness/pdz2.csv")
    ca = {
        code: [
            float(row["ca_angstrom"])
            for row in nmr
            if (row["pdb"], row["cutoff_angstrom"], row["factor"]) == (code, "7", "0.5")
        ]
        for code in ("7QCX", "7QCY")
    }
    assert len(ca["7QCX"]) == len(ca["7QCY"]) == 40
    assert fmean(ca["7QCY"]) - fmean(ca["7QCX"]) == pytest.approx(3.254356, abs=1e-6)
    for r in results[::2]:
        assert all(
            float(r[field]) < 0
            for field in (
                "delta_angstrom",
                "first_half_angstrom",
                "second_half_angstrom",
            )
        )


def test_invalid_frames_stop_before_any_summary(frames):
    np = pytest.importorskip("numpy")

    # Lightweight NetCDF stand-ins. No MolSysMT call is needed on these paths.
    class Variable(SimpleNamespace):
        def __len__(self):
            return len(self.data)

        def __getitem__(self, index):
            return self.data[index]

    times = Variable(
        data=np.tile(list(frames.CLOCK_PS), 10),
        dimensions=("frame",),
        units="picosecond",
    )
    shape = (18000, 1, 3)
    xyz = Variable(
        data=np.zeros(shape),
        dimensions=("frame", "atom", "spatial"),
        shape=shape,
        units="nanometer",
    )

    def check(seen=None):
        return next(
            frames.trajectory_rows(
                {"time": times, "coordinates": xyz},
                "control",
                [0],
                1,
                set() if seen is None else seen,
            )
        )

    with pytest.raises(ValueError, match="unexpected coordinates"):
        check()
    xyz.units = "angstrom"
    xyz.data[400, 0, 0] = np.inf
    with pytest.raises(ValueError, match="invalid coordinates"):
        check()
    xyz.data[400, 0, 0] = 0
    times.data = np.ma.array(times.data)
    times.data[17999] = np.ma.masked
    with pytest.raises(ValueError, match="invalid time"):
        check()
    times.data = times.data.data
    fingerprint = hashlib.sha256(xyz.data[:1800].tobytes()).digest()
    with pytest.raises(ValueError, match="duplicate receptor"):
        check({fingerprint})


def test_live_pdz2_sampling_and_attribution(case):
    root = os.environ.get("ALLOMT_PDZ2_MD")
    structures = os.environ.get("ALLOMT_PDZ2_STRUCTURES")
    if not root or not structures:
        pytest.skip(
            "Set ALLOMT_PDZ2_MD and ALLOMT_PDZ2_STRUCTURES to the input directories"
        )
    import ackredit

    with ackredit.session("PDZ2 trajectories"):
        observations = case.measure(Path(root), Path(structures))
        case.credit_inputs(ackredit)
        captured = ackredit.get_attribution()
        bib = captured.report("bibtex")
        uses = captured.to_dict()["uses"]
    for expected, actual in zip(read(EVIDENCE / "runs.csv"), observations, strict=True):
        assert expected.keys() == actual.keys()
        for k, v in expected.items():
            if k.endswith("_angstrom"):
                assert float(actual[k]) == pytest.approx(float(v), abs=2e-6, rel=0)
            else:
                assert str(actual[k]) == v
    sources = (
        "10.5061/dryad.3r2280gf2",
        "10.2210/pdb7QCX/pdb",
        "10.1038/s41467-022-33687-x",
        "10.1371/journal.pone.0265194",
    )
    assert {u["item_id"] for u in uses if "data_source" in u["roles"]} == {
        "doi:" + doi.lower() for doi in sources
    }
    assert all(bib.count("doi = {" + doi + "}") == 1 for doi in sources)
    for project in ("10.5281/zenodo.1298752", "10.5281/zenodo.8092688"):
        assert bib.count("doi = {" + project + "}") == 1
    software = {
        u["context"]["software"] for u in uses if "executed_software" in u["roles"]
    }
    assert software == {"MolSysMT", "OpenMM", "PyUnitWizard", "netCDF4", "NumPy"}
    assert len(uses) == bib.count("@") == 9
    assert not any(
        name in bib
        for name in (
            "7QCY",
            "10.1371/journal.pbio.1001651",
            "NetworkX",
            "ElastNetMT",
            "LandscapeMT",
        )
    )
    with ackredit.session("table only"):
        assert len(list(case.summarize(observations))) == 4
        assert not ackredit.get_attribution().to_dict()["uses"]


def test_source_registrations_coexist_in_one_session(case):
    """Exercise the two registration paths without repeating their measurements."""
    ackredit = pytest.importorskip("ackredit")
    for name in (
        "elastnetmt",
        "molsysmt",
        "pyunitwizard",
        "netCDF4",
        "openmm",
        "numpy",
    ):
        pytest.importorskip(name)
    import replay_conformer_stiffness as conformers

    with ackredit.session("combined source registration"):
        conformers.credit_inputs(ackredit, "pdz2")
        case.credit_inputs(ackredit)
        records = ackredit.get_attribution()
        bib = records.report("bibtex")
        uses = records.to_dict()["uses"]
    assert bib.count("doi = {10.5281/zenodo.1298752}") == 1
    assert bib.count("doi = {10.2210/pdb7QCX/pdb}") == 1
    assert (len(uses), bib.count("@")) == (14, 10)
