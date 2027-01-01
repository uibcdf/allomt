"""CHESPA uncertainty from independent, complete, paired shift experiments."""

from dataclasses import dataclass
from itertools import product
from math import fsum
from random import Random

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import BOOTSTRAP, CHESPA
from .functional_modulation import _finite, _text
from .functional_mutation import ResidueIdentity
from .functional_prediction import _quantile
from .nmr_allostery import (
    AmideShift,
    CHESPAProjection,
    NMRShiftContext,
    NMRShiftProfile,
    _panel,
    _project_profile,
)


@dataclass(frozen=True)
class NMRShiftBlock:
    block_id: str
    profiles: tuple[NMRShiftProfile, ...]
    provenance: str

    def __post_init__(self):
        _text(self.block_id, "independent experiment ID")
        _text(self.provenance, "paired shift provenance")
        object.__setattr__(self, "profiles", _sequence(self.profiles, "shift profiles"))


@dataclass(frozen=True)
class CHESPAReplicateResidue:
    residue: ResidueIdentity
    projection_of_mean: CHESPAProjection
    fractional_shift_interval: tuple[float, float] | None
    valid_resamples: int
    status: str


@dataclass(frozen=True)
class CHESPAReplicates(CitedResult):
    context: NMRShiftContext
    conditions: tuple[str, ...]
    blocks: tuple[NMRShiftBlock, ...]
    independence: str
    nitrogen_scale: float
    minimum_reference_shift: float
    confidence: float
    max_draws: int
    draws: int
    resampling: str
    seed: int
    residues: tuple[CHESPAReplicateResidue, ...]


def _mean_profile(blocks, index, draw):
    profiles = tuple(blocks[i].profiles[index] for i in draw)
    shifts = tuple(
        None
        if any(p.shifts[j] is None for p in profiles)
        else AmideShift(
            *(
                fsum(getattr(p.shifts[j], field) / len(profiles) for p in profiles)
                for field in ("proton", "nitrogen")
            )
        )
        for j in range(3)
    )
    return NMRShiftProfile(
        profiles[0].residue, shifts, "equal independent-block mean of paired shifts"
    )


def assess_chespa_replicates(
    context,
    *,
    reference,
    activated,
    perturbed,
    blocks,
    independence,
    nitrogen_scale=0.2,
    minimum_reference_shift=0.05,
    confidence=0.95,
    max_draws=4096,
    seed=0,
):
    """Bootstrap complete experimental blocks, then project the averaged shifts.

    All three conditions and both nuclei travel together, as do residues from
    the same experiment. This estimates the projection of the mean, not the mean
    of per-replicate ratios. Missing profiles withhold that residue's aggregate.
    A single block has no interval. If any bootstrap reference is unresolved,
    report unstable_reference and withhold its interval; never silently discard
    bad draws. Uncertainty concerns declared independent blocks, not accuracy of
    the two-state axis, shared reference bias or an absolute population.
    """
    blocks = _sequence(blocks, "NMR blocks")
    if not blocks or any(not isinstance(b, NMRShiftBlock) for b in blocks):
        raise TypeError("supply nonempty NMRShiftBlock records")
    if len({b.block_id for b in blocks}) != len(blocks):
        raise ValueError("NMR block IDs must be unique")
    _text(independence, "independent block declaration")
    conditions = (reference, activated, perturbed)
    for block in blocks:
        _, _, scale = _panel(context, conditions, block.profiles, nitrogen_scale)
        if tuple(p.residue for p in block.profiles) != tuple(
            p.residue for p in blocks[0].profiles
        ):
            raise ValueError("blocks must share the exact ordered residue assignments")
    cutoff = _finite(minimum_reference_shift, "reference resolution")
    confidence = _finite(confidence, "confidence")
    if cutoff < 0 or not 0 < confidence < 1:
        raise ValueError("require nonnegative resolution and 0 < confidence < 1")
    if type(max_draws) is not int or max_draws < 2 or type(seed) is not int:
        raise ValueError("max_draws must be an integer >=2 and seed an integer")
    count = len(blocks)
    point = tuple(
        _project_profile(_mean_profile(blocks, i, range(count)), scale, cutoff)
        for i in range(len(blocks[0].profiles))
    )
    samples = [[] for _ in point]
    draws, mode = 0, "single_block" if count == 1 else "not_run"
    if count > 1 and any(p.status == "computed" for p in point):
        total = 1
        for _ in blocks:
            total *= count
            if total > max_draws:
                break
        rng = Random(seed)
        indices = (
            product(range(count), repeat=count)
            if total <= max_draws
            else (tuple(rng.randrange(count) for _ in blocks) for _ in range(max_draws))
        )
        for draw in indices:
            draws += 1
            for i, p in enumerate(point):
                if p.status != "computed":
                    continue
                sample = _project_profile(_mean_profile(blocks, i, draw), scale, cutoff)
                if sample.status == "computed":
                    samples[i].append(sample.fractional_shift)
        mode = "exact" if total <= max_draws else "monte_carlo"
    results = []
    for p, values in zip(point, samples, strict=True):
        interval = None
        status = (
            p.status
            if p.status != "computed"
            else "single_block"
            if count == 1
            else "unstable_reference"
        )
        if draws and len(values) == draws:
            values.sort()
            tail = (1 - confidence) / 2
            interval = (_quantile(values, tail), _quantile(values, 1 - tail))
            status = "estimated"
        results.append(
            CHESPAReplicateResidue(p.residue, p, interval, len(values), status)
        )
    criteria = (
        [(CHESPA, "CHESPA projection of mean paired amide shifts")]
        if any(p.status == "computed" for p in point)
        else []
    )
    if draws:
        criteria.append(
            (BOOTSTRAP, "resample whole independent paired NMR experiments")
        )
    return CHESPAReplicates(
        context,
        conditions,
        blocks,
        independence,
        scale,
        cutoff,
        confidence,
        max_draws,
        draws,
        mode,
        seed,
        tuple(results),
        attribution=record("assess_chespa_replicates", *criteria),
    )
