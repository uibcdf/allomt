"""Build contact-supported communication models from within-run motion."""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from math import fsum, isclose, sqrt
from statistics import fmean

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import DISPLACEMENT_CORRELATION
from .communication import CommunicationModel
from .functional_modulation import _finite, _text
from .site_assessment import ReceptorContext, _atoms, _index

_Matrix = tuple[tuple[float, ...], ...]
_Pair = tuple[int, int]


@dataclass(frozen=True)
class MotionRun:
    """Complete observations of one aligned, separately centered trajectory.

    In node order, relative_covariance[i,j] is the mean dot product of
    displacement vectors i and j divided by the total mean squared
    displacement of all nodes. This dimensionless matrix has unit trace.
    Contact counts use reference atom indices. Omit a pair only if it was
    observed in every frame and never contacted.
    """

    label: str
    frames: int
    node_atoms: Sequence[int]
    relative_covariance: Sequence[Sequence[float]]
    contact_counts: Mapping[_Pair, int]


@dataclass(frozen=True)
class MotionNetwork(CitedResult):
    """Equal-run communication model with individual signed correlations.

    Matrices follow model.node_atoms. Contact fractions include all pairs
    with positive support, even those below the inclusion threshold.
    """

    model: CommunicationModel
    frame_counts: dict[str, int]
    run_correlations: dict[str, _Matrix]
    contact_fractions: dict[_Pair, float]
    min_contact_fraction: float


def _correlations(run, positions):
    rows = tuple(
        _sequence(row, "covariance row")
        for row in _sequence(run.relative_covariance, "relative covariance")
    )
    n = len(positions)
    if len(rows) != n or any(len(row) != n for row in rows):
        raise ValueError("relative covariance must be square in node order")
    diagonal = [_finite(rows[i][i], "node variance") for i in range(n)]
    if not all(0 < v <= 1 for v in diagonal) or not isclose(
        fsum(diagonal), 1.0, rel_tol=1e-10
    ):
        raise ValueError("need positive node variances and unit covariance trace")
    scale = [sqrt(v) for v in diagonal]
    result = [[0.0] * n for _ in range(n)]
    for i, a in enumerate(positions):
        result[i][i] = 1.0
        for j, b in enumerate(positions[:i]):
            denom = scale[a] * scale[b]
            x = _finite(rows[a][b], "covariance") / denom
            y = _finite(rows[b][a], "covariance") / denom
            if max(abs(x), abs(y)) > 1 + 1e-12 or not isclose(
                x, y, abs_tol=1e-12, rel_tol=0
            ):
                raise ValueError(
                    "expected symmetric displacement correlations within [-1, 1]"
                )
            result[i][j] = result[j][i] = max(-1.0, min(1.0, (x + y) / 2))
    return tuple(map(tuple, result))


def build_motion_network(
    runs: Iterable[MotionRun],
    *,
    reference: ReceptorContext,
    min_contact_fraction: float,
    provenance: str,
) -> MotionNetwork:
    """Prepare a signed motion model for routes or violin communities.

    Use a common receptor, alignment protocol and contact rule. Supply
    one complete MotionRun per distinct sampling unit. Atom order may
    differ. The output uses the first run's order. Average signed
    correlations and contact fractions separately, weighting each run
    equally regardless of length. Round the mean contact fraction once
    before comparing it to min_contact_fraction in (0, 1]. Include edges
    at equality, including those with zero mean correlation.
    A fixed node has undefined correlation and invalidates the input.
    No centering across runs, partial observations or imputation.
    """
    if not isinstance(reference, ReceptorContext):
        raise TypeError("supply a ReceptorContext")
    _text(provenance, "motion provenance")
    threshold = _finite(min_contact_fraction, "min_contact_fraction")
    if not 0 < threshold <= 1:
        raise ValueError("min_contact_fraction must be in (0, 1]")
    nodes = None
    sizes, matrices, fractions = {}, {}, {}
    for run in runs:
        if not isinstance(run, MotionRun):
            raise TypeError("each run must be a MotionRun")
        _text(run.label, "run label")
        frames = _index(run.frames, "frame count")
        if frames < 2 or run.label in sizes:
            raise ValueError("each run needs a unique label and at least two frames")
        atoms = _atoms(
            _sequence(run.node_atoms, "node atoms"),
            "node atoms",
            len(reference.atom_groups),
        )
        if nodes is None:
            nodes = atoms
        index = {a: i for i, a in enumerate(atoms)}
        if index.keys() != set(nodes):
            raise ValueError("all runs must cover the same reference atoms")
        matrices[run.label] = _correlations(run, tuple(index[a] for a in nodes))
        sizes[run.label] = frames
        if not isinstance(run.contact_counts, Mapping):
            raise TypeError("supply an atom-pair contact count mapping")
        seen = set()
        for pair, count in run.contact_counts.items():
            a, b = sorted(_index(atom, "contact atom") for atom in pair)
            count = _index(count, "contact count")
            if (
                a == b
                or a not in index
                or b not in index
                or (a, b) in seen
                or count > frames
            ):
                raise ValueError("invalid or duplicate contact on the run axis")
            seen.add((a, b))
            if count:
                pair = (a, b)
                fractions[pair] = fractions.get(pair, 0) + Fraction(count, frames)
    if nodes is None:
        raise ValueError("supply at least one motion run")

    occupancy = {
        pair: float(total / len(sizes)) for pair, total in sorted(fractions.items())
    }
    contacts = tuple(pair for pair, value in occupancy.items() if value >= threshold)
    mean = tuple(
        tuple(fmean(values) for values in zip(*rows, strict=True))
        for rows in zip(*matrices.values(), strict=True)
    )
    model = CommunicationModel(reference, nodes, contacts, mean, provenance)
    return MotionNetwork(
        model,
        sizes,
        matrices,
        occupancy,
        threshold,
        attribution=record(
            "build_motion_network",
            (
                DISPLACEMENT_CORRELATION,
                "within-run normalized displacement dot products",
            ),
        ),
    )
