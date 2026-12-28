"""Native CARDS analysis of synchronized dihedrals in continuous segments."""

from collections import Counter
from collections.abc import Iterable, Mapping, Set
from dataclasses import dataclass
from itertools import combinations, pairwise
from math import fsum, log, log2, remainder
from numbers import Integral

from ._ackredit import CitedResult, record
from ._references import CARDS, INFORMATION, PERSISTENCE_EXCHANGE, TRANSITION_ASSIGNMENT
from .functional_modulation import _finite, _text
from .reporter_dependence import _information
from .thermodynamic_coupling import ThermodynamicQuantity, _fixed_quantity


def _sequence(values, label):
    if isinstance(values, (str, bytes, Set, Mapping)):
        raise TypeError(f"supply ordered {label}")
    return tuple(values)


def _indices(values, label):
    values = _sequence(values, label)
    if any(isinstance(i, bool) or not isinstance(i, Integral) or i < 0 for i in values):
        raise ValueError(f"{label} must be nonnegative integer indices")
    return tuple(map(int, values))


@dataclass(frozen=True)
class CardsDihedral:
    """One angle series and its ordered periodic rotamer cores, all in degrees.

    The center order defines the rotamer labels. Supply a stable name and
    optionally the four source atom indices in the order used for the angle.
    """

    name: str
    angles: tuple[float, ...]
    centers: tuple[float, ...]
    core_width: float
    unit: str
    atom_indices: tuple[int, ...] = ()

    def __post_init__(self):
        _text(self.name, "dihedral name")
        if self.unit != "degree":
            raise ValueError("supply angles, centers and core width in degree")
        angles = tuple(_finite(v, "angle") for v in _sequence(self.angles, "angles"))
        centers = tuple(
            _finite(v, "center") % 360 for v in _sequence(self.centers, "centers")
        )
        width = _finite(self.core_width, "core width")
        if len(centers) < 2 or width <= 0:
            raise ValueError("use at least two centers and a positive core width")
        if any(
            abs(remainder(a - b, 360)) <= width for a, b in combinations(centers, 2)
        ):
            raise ValueError("leave a buffer between all periodic cores")
        atoms = _indices(self.atom_indices, "atom indices")
        if atoms and (len(atoms) != 4 or len(set(atoms)) != 4):
            raise ValueError("a dihedral needs four distinct atom indices")
        object.__setattr__(self, "angles", angles)
        object.__setattr__(self, "centers", centers)
        object.__setattr__(self, "core_width", width)
        object.__setattr__(self, "atom_indices", atoms)


@dataclass(frozen=True)
class CardsTrajectory:
    """One continuous, uniformly sampled segment. Split at gaps and restarts."""

    target: str
    condition: str
    segment_id: str
    frame_indices: tuple[int, ...]
    frame_interval: ThermodynamicQuantity
    dihedrals: tuple[CardsDihedral, ...]
    provenance: str

    def __post_init__(self):
        for field in ("target", "condition", "segment_id", "provenance"):
            _text(getattr(self, field), field)
        if _fixed_quantity(self.frame_interval, "ps", "frame interval") <= 0:
            raise ValueError("frame interval must be positive")
        frames = _indices(self.frame_indices, "frame indices")
        strides = {b - a for a, b in pairwise(frames)}
        if len(strides) != 1 or min(strides) <= 0:
            raise ValueError(
                "supply at least two increasing, uniformly spaced frame indices"
            )
        traces = _sequence(self.dihedrals, "dihedrals")
        if not all(isinstance(d, CardsDihedral) for d in traces):
            raise TypeError("supply CardsDihedral observations")
        if len(traces) < 2 or len({d.name for d in traces}) != len(traces):
            raise ValueError("supply at least two uniquely named dihedrals")
        quartets = [
            min(d.atom_indices, d.atom_indices[::-1]) for d in traces if d.atom_indices
        ]
        if len(set(quartets)) != len(quartets):
            raise ValueError("do not compare an atom quartet with itself")
        if any(len(d.angles) != len(frames) for d in traces):
            raise ValueError("each angle series must match the frame indices")
        object.__setattr__(self, "frame_indices", frames)
        object.__setattr__(self, "dihedrals", traces)


@dataclass(frozen=True)
class CardsAssignment:
    """Aligned labels for one segment. None indicates an unassigned frame."""

    segment_id: str
    rotamers: tuple[int | None, ...]
    transition_frames: tuple[int, ...]
    disorder: tuple[int | None, ...]


@dataclass(frozen=True)
class CardsDynamics:
    """Pooled per-dihedral waiting times in sampling steps, with segment labels."""

    name: str
    persistence_steps: float | None
    exchange_steps: float | None
    complete_intervals: int
    separable: bool | None
    assignments: tuple[CardsAssignment, ...]


@dataclass(frozen=True)
class CardsChannel:
    """Empirical information on the indicated frames and its channel capacity."""

    frames: int
    bits: float
    capacity_bits: float
    observed_states: tuple[int, int]

    @property
    def both_vary(self) -> bool:
        """False when a constant label forces mutual information to zero."""
        return min(self.observed_states) > 1

    @property
    def normalized(self) -> float:
        return self.bits / self.capacity_bits


@dataclass(frozen=True)
class CardsPair:
    """Pair terms in first/second order. S means rotamer and D means disorder.

    The four terms share complete intervals. A separate structural estimate
    uses every frame with both rotamers assigned.
    """

    first: str
    second: str
    structural_all: CardsChannel | None
    ss: CardsChannel | None
    sd: CardsChannel | None
    ds: CardsChannel | None
    dd: CardsChannel | None

    @property
    def disorder_mediated(self) -> float | None:
        if self.sd is None or self.ds is None or self.dd is None:
            return None
        return fsum((self.sd.normalized, self.ds.normalized, self.dd.normalized))

    @property
    def holistic(self) -> float | None:
        dm = self.disorder_mediated
        return None if self.ss is None or dm is None else self.ss.normalized + dm


@dataclass(frozen=True)
class CardsAnalysis(CitedResult):
    """Dihedral dynamics and unique pair correlations for one condition."""

    trajectories: tuple[CardsTrajectory, ...]
    likelihood_cutoff: float
    dynamics: tuple[CardsDynamics, ...]
    pairs: tuple[CardsPair, ...]


def _rotamers(trace):
    labels = []
    changes = []
    initial = state = None
    for pos, angle in enumerate(trace.angles):
        for index, center in enumerate(trace.centers):
            if abs(remainder(angle - center, 360)) <= trace.core_width / 2:
                if state is None:
                    initial = pos
                elif index != state:
                    changes.append(pos)
                state = index
                break
        labels.append(state)
    return tuple(labels), initial, changes


def _dynamics(name, segments, assigned, cutoff):
    wait_sum = n_waits = duration = intervals = 0
    for _, initial, changes in assigned:
        if not changes:
            continue
        # Each frame up to the last change has an observed strict next
        # transition. For a span of d steps these waits are d, ..., 1.
        for start, stop in pairwise([initial, *changes]):
            d = stop - start
            wait_sum += d * (d + 1) // 2
            n_waits += d
        # Only intervals with two observed transitions inform exchange.
        duration += changes[-1] - changes[0]
        intervals += len(changes) - 1
    persistence = wait_sum / n_waits if n_waits else None
    exchange = duration / intervals if intervals else None
    # Compare the two means exactly at the published threefold boundary.
    separable = wait_sum * intervals >= 3 * duration * n_waits if intervals else None
    labels = []
    for segment, (states, _, changes) in zip(segments, assigned, strict=True):
        disorder = [None] * len(states)
        for start, stop in pairwise(changes):
            d = stop - start
            # Compare exponential densities in log space to avoid underflow.
            log_ratio = log(persistence / exchange) + d * (
                1 / persistence - 1 / exchange
            )
            disordered = separable and log_ratio > log(cutoff)
            disorder[start:stop] = [int(disordered)] * d
        labels.append(
            CardsAssignment(
                segment.segment_id,
                states,
                tuple(segment.frame_indices[i] for i in changes),
                tuple(disorder),
            )
        )
    return CardsDynamics(
        name, persistence, exchange, intervals, separable, tuple(labels)
    )


def _channel(counts, capacity):
    if not counts:
        return None
    support = len({x for x, _ in counts}), len({y for _, y in counts})
    return CardsChannel(counts.total(), _information(counts), capacity, support)


def _counts(left, right):
    structural, ss, sd, ds, dd = (Counter() for _ in range(5))
    for a, b in zip(left, right, strict=True):
        for x, y, u, v in zip(
            a.rotamers, b.rotamers, a.disorder, b.disorder, strict=True
        ):
            if x is None or y is None:
                continue
            structural[x, y] += 1
            if u is None or v is None:
                continue
            ss[x, y] += 1
            sd[x, v] += 1
            ds[u, y] += 1
            dd[u, v] += 1
    return structural, ss, sd, ds, dd


def _from_counts(first, second, capacity, counts):
    structural, ss, sd, ds, dd = counts
    return CardsPair(
        first,
        second,
        _channel(structural, capacity),
        _channel(ss, capacity),
        _channel(sd, 1),
        _channel(ds, 1),
        _channel(dd, 1),
    )


def _pair(left, right, capacity):
    counts = _counts(left.assignments, right.assignments)
    return _from_counts(left.name, right.name, capacity, counts)


def _prepare(trajectories, likelihood_cutoff):
    segments = tuple(trajectories)
    if not segments or not all(isinstance(s, CardsTrajectory) for s in segments):
        raise ValueError("supply at least one CardsTrajectory")
    if len({s.segment_id for s in segments}) != len(segments):
        raise ValueError("each segment needs a distinct identity")
    cutoff = _finite(likelihood_cutoff, "likelihood cutoff")
    if cutoff <= 0:
        raise ValueError("likelihood cutoff must be positive")
    ref = segments[0]
    by_name = []
    for segment in segments:
        if (segment.target, segment.condition, segment.frame_interval) != (
            ref.target,
            ref.condition,
            ref.frame_interval,
        ):
            raise ValueError(
                "segments must share the target, condition and frame interval"
            )
        lookup = {d.name: d for d in segment.dihedrals}
        if lookup.keys() != {d.name for d in ref.dihedrals}:
            raise ValueError("segments must share dihedral names")
        for d in ref.dihedrals:
            other = lookup[d.name]
            if (d.centers, d.core_width, d.atom_indices) != (
                other.centers,
                other.core_width,
                other.atom_indices,
            ):
                raise ValueError(
                    "segments must share core definitions and atom mappings"
                )
        by_name.append(lookup)
    return segments, cutoff, by_name


def _criteria(dynamics, pairs):
    criteria = [
        (CARDS, "dihedral-pair CARDS analysis"),
        (TRANSITION_ASSIGNMENT, "transition-based assignment between rotamer cores"),
    ]
    if any(d.complete_intervals for d in dynamics):
        criteria.append((PERSISTENCE_EXCHANGE, "persistence and exchange times"))
    if any(p.structural_all is not None for p in pairs):
        criteria.append((INFORMATION, "discrete mutual information"))
    return criteria


def analyze_cards(
    trajectories: Iterable[CardsTrajectory], *, likelihood_cutoff: float = 3.0
) -> CardsAnalysis:
    """Measure structural and disorder-mediated coupling following Singh and Bowman.

    Supply continuous trajectory segments of one condition with the same
    frame spacing in ps. Angles and periodic core definitions use degrees.
    Preserve time order within each segment. Persistence and exchange are
    pooled per dihedral without making transitions across segments.

    Buffered angles retain the last visited core. Dynamical labels (0 ordered,
    1 disordered) require two bounding transitions. Each pair uses the same
    complete frames for SS, SD, DS and DD. Scores measure association, with
    no directional, significance or equilibrium interpretation.
    """
    segments, cutoff, by_name = _prepare(trajectories, likelihood_cutoff)
    ref = segments[0]
    dynamics = tuple(
        _dynamics(d.name, segments, [_rotamers(row[d.name]) for row in by_name], cutoff)
        for d in ref.dihedrals
    )
    sizes = {d.name: len(d.centers) for d in ref.dihedrals}
    pairs = tuple(
        _pair(a, b, log2(min(sizes[a.name], sizes[b.name])))
        for a, b in combinations(dynamics, 2)
    )
    return CardsAnalysis(
        segments,
        cutoff,
        dynamics,
        pairs,
        attribution=record("analyze_cards", *_criteria(dynamics, pairs)),
    )
