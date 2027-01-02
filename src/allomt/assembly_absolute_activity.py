"""Check invariant two-state activities against bounded absolute observations."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations

from ._private.validation import _sequence
from .assembly_bounds import BoundedAssemblyActivity
from .assembly_function import _readout_on_scale
from .functional_modulation import FunctionalReadout, _finite


@dataclass(frozen=True)
class AssemblyActivityObservation:
    composition: BoundedAssemblyActivity
    total_activity: FunctionalReadout | None

    def __post_init__(self):
        if not isinstance(self.composition, BoundedAssemblyActivity):
            raise TypeError("supply a BoundedAssemblyActivity composition")
        if self.total_activity is not None:
            _readout_on_scale(self.total_activity, self.composition.context)


@dataclass(frozen=True)
class TwoStateActivityRegion:
    ordering: str
    vertices: tuple[tuple[float, float], ...]


@dataclass(frozen=True)
class TwoStateAbsoluteActivityFit:
    observations: tuple[AssemblyActivityObservation, ...]
    state_order: tuple[str, str]
    regions: tuple[TwoStateActivityRegion, ...]
    missing_activity_exposures: tuple[tuple[str, ...], ...]
    ranges: tuple[tuple[float, float], tuple[float, float]] | None
    status: str


def _exact(value):
    return Fraction(str(value))


def _second_fraction(composition):
    first, second = composition.states
    a, b = map(_exact, first.fraction_bounds)
    c, d = map(_exact, second.fraction_bounds)
    return max(c, 1 - b), min(d, 1 - a)


def _activity_point(point):
    return tuple(_finite(float(x), "assembly state activity") for x in point)


def _region_vertices(constraints):
    """Intersect bounded half-plane pairs, including line and point regions."""
    vertices = set()
    for (a, b, c), (d, e, f) in combinations(constraints, 2):
        determinant = a * e - b * d
        if not determinant:
            continue
        x, y = (c * e - b * f) / determinant, (a * f - c * d) / determinant
        if all(p * x + q * y <= r for p, q, r in constraints):
            vertices.add((x, y))
    return tuple(sorted(vertices))


def fit_bounded_two_state_activities(observations, *, max_exposures=32):
    """Fit one common two-state activity pair to absolute observations.

    Require matching context, ordered state definitions and finite shared
    per-state calibration intervals. At each exposure the unknown normalized
    composition may range within its supplied bounds. For each activity
    ordering, two linear inequalities ensure that the mixture range
    intersects the observed absolute activity interval. Missing activity
    bounds do not constrain a region. The compatibility check assumes no
    cross-exposure constraints on fractions beyond their separate intervals.
    """
    observations = _sequence(observations, "assembly activity observations")
    if not observations or any(
        not isinstance(r, AssemblyActivityObservation) for r in observations
    ):
        raise ValueError("supply nonempty AssemblyActivityObservation records")
    if type(max_exposures) is not int or max_exposures < 1:
        raise ValueError("max_exposures must be a positive integer")
    if len(observations) > max_exposures:
        raise ValueError("assembly exposures exceed the exact-region work budget")
    anchor = observations[0].composition
    states = tuple(r.state for r in anchor.states)
    prior = tuple(r.activity_bounds for r in anchor.states)
    if len(states) != 2 or any(
        r.composition.context != anchor.context
        or tuple(s.state for s in r.composition.states) != states
        or tuple(s.activity_bounds for s in r.composition.states) != prior
        for r in observations
    ):
        raise ValueError(
            "require shared context, two ordered states and common activity calibration"
        )
    if len({r.composition.exposures for r in observations}) != len(observations):
        raise ValueError("each exposure history must appear once")
    state_order = tuple(state.assembly_id for state in states)
    constrained, missing = [], []
    for obs in observations:
        if obs.total_activity is None or obs.total_activity.bounds is None:
            missing.append(obs.composition.exposures)
        else:
            constrained.append(
                (
                    _second_fraction(obs.composition),
                    tuple(map(_exact, obs.total_activity.bounds)),
                )
            )
    missing = tuple(missing)
    if None in prior:
        return TwoStateAbsoluteActivityFit(
            observations, state_order, (), missing, None, "unknown_state_calibration"
        )
    (x0, x1), (y0, y1) = (tuple(map(_exact, interval)) for interval in prior)
    zero, one = Fraction(0), Fraction(1)
    box = [(one, zero, x1), (-one, zero, -x0), (zero, one, y1), (zero, -one, -y0)]
    regions, feasible = [], []
    for increasing in (True, False):
        sign = one if increasing else -one
        constraints = [*box, (sign, -sign, zero)]
        for (p0, p1), (low, high) in constrained:
            at_min, at_max = (p0, p1) if increasing else (p1, p0)
            constraints.append((1 - at_min, at_min, high))
            constraints.append((at_max - 1, -at_max, -low))
        vertices = _region_vertices(constraints)
        if vertices:
            feasible.extend(vertices)
            regions.append(
                TwoStateActivityRegion(
                    "state_1_le_state_2" if increasing else "state_1_ge_state_2",
                    tuple(_activity_point(v) for v in vertices),
                )
            )
    ranges = (
        tuple(
            _activity_point((min(v[i] for v in feasible), max(v[i] for v in feasible)))
            for i in range(2)
        )
        if feasible
        else None
    )
    status = (
        "incompatible" if not feasible else "incomplete" if missing else "compatible"
    )
    return TwoStateAbsoluteActivityFit(
        observations, state_order, tuple(regions), missing, ranges, status
    )
