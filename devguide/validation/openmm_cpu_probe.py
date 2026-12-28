"""Time short CPU blocks on two pinned MolSysMT frames for the #54 cost estimate.

Run only as described in simulation_budget.md. This developer probe reads
local HDF5 files. It discards all positions and produces no physical estimate.
"""

import argparse
import hashlib
import math
import statistics
import time
from pathlib import Path

import mdtraj as md
import openmm as mm
from openmm import app, unit

INPUTS = {
    "traj_pentalanine.h5": "aedcb9817e0a398b7a718104e13dd2d94e7819f0536ccea343cf6faa3dc69475",
    "traj_chicken_villin_HP35_solvated.h5": "701372a9749186302717c0c85027e6177bebdeb43a09620f43b930f692898959",
}
STEPS = 5


def _time_blocks(path, explicit):
    if path.name not in INPUTS or (explicit and "solvated" not in path.name):
        raise ValueError("Use a pinned input with the requested solvent available")
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if digest != INPUTS[path.name]:
        raise ValueError(f"Unexpected input {path.name}")
    frame = md.load_frame(str(path), index=0)
    if explicit:
        topology = frame.topology.to_openmm()
        topology.setPeriodicBoxVectors(frame.openmm_boxes(0))
        solvent = "amber14/tip3p.xml"
    else:
        frame = frame.atom_slice(frame.topology.select("protein"))
        topology = frame.topology.to_openmm()
        solvent = "implicit/obc2.xml"
    system = app.ForceField("amber14-all.xml", solvent).createSystem(
        topology,
        nonbondedMethod=app.PME if explicit else app.NoCutoff,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=app.HBonds,
    )
    integrator = mm.LangevinMiddleIntegrator(
        300 * unit.kelvin, 1 / unit.picosecond, 2 * unit.femtosecond
    )
    integrator.setRandomNumberSeed(54)
    context = mm.Context(
        system, integrator, mm.Platform.getPlatformByName("CPU"), {"Threads": "1"}
    )
    context.setPositions(frame.openmm_positions(0))
    context.setVelocitiesToTemperature(300 * unit.kelvin, 54)
    integrator.step(3)
    durations = []
    for _ in range(3):
        start = time.perf_counter()
        integrator.step(STEPS)
        durations.append(time.perf_counter() - start)
        energy = context.getState(energy=True).getPotentialEnergy()
        if not math.isfinite(energy.value_in_unit(unit.kilojoule_per_mole)):
            raise ArithmeticError("Nonfinite energy during timing")
    print(path.name, solvent, frame.n_atoms, "atoms,", durations, "seconds per block")
    print(statistics.median(durations) * 500_000 / STEPS / 3600, "projected hours/ns")
    if Path("/proc/self/status").exists():
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith(("Threads:", "VmPeak:", "Cpus_allowed_list:")):
                print(line)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--explicit", action="store_true")
    args = parser.parse_args()
    print("OpenMM", mm.__version__, "MDTraj", md.__version__)
    _time_blocks(args.input, args.explicit)
