"""CHESPA projections and the residue-correlation stage of CHESCA."""

from dataclasses import dataclass
from math import fsum, hypot

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import CHESCA, CHESPA
from .functional_modulation import _finite, _text
from .functional_mutation import ResidueIdentity


@dataclass(frozen=True)
class NMRShiftContext:
    """Matched assignments, construct and conditions; shifts are in ppm."""

    target: str
    construct: str
    conditions: str
    assumptions: str

    def __post_init__(self):
        for name in self.__dataclass_fields__:
            _text(getattr(self, name), name)


@dataclass(frozen=True)
class AmideShift:
    proton: float
    nitrogen: float

    def __post_init__(self):
        for name in ("proton", "nitrogen"):
            object.__setattr__(self, name, _finite(getattr(self, name), name))


@dataclass(frozen=True)
class NMRShiftProfile:
    """One unambiguous residue assignment across the entire ordered panel.

    None means an unavailable or ambiguous assignment, never zero shift.
    """

    residue: ResidueIdentity
    shifts: tuple[AmideShift | None, ...]
    provenance: str

    def __post_init__(self):
        if not isinstance(self.residue, ResidueIdentity):
            raise TypeError("supply a ResidueIdentity")
        shifts = _sequence(self.shifts, "amide shifts")
        if any(s is not None and not isinstance(s, AmideShift) for s in shifts):
            raise TypeError("supply AmideShift records or None")
        object.__setattr__(self, "shifts", shifts)
        _text(self.provenance, "shift provenance")


def _panel(context, conditions, profiles, nitrogen_scale):
    if not isinstance(context, NMRShiftContext):
        raise TypeError("supply an NMRShiftContext")
    conditions = _sequence(conditions, "NMR conditions")
    for condition in conditions:
        _text(condition, "NMR condition")
    if len(set(conditions)) != len(conditions):
        raise ValueError("NMR conditions must be unique")
    profiles = _sequence(profiles, "shift profiles")
    if not profiles or any(not isinstance(p, NMRShiftProfile) for p in profiles):
        raise TypeError("supply nonempty NMRShiftProfile records")
    if len({(p.residue.chain_id, p.residue.residue_id) for p in profiles}) != len(
        profiles
    ):
        raise ValueError("residue assignments must be unique")
    if any(len(p.shifts) != len(conditions) for p in profiles):
        raise ValueError("every profile must cover the same ordered condition panel")
    scale = _finite(nitrogen_scale, "nitrogen scale")
    if scale <= 0:
        raise ValueError("nitrogen scale must be positive")
    return conditions, profiles, scale


@dataclass(frozen=True)
class CHESPAProjection:
    residue: ResidueIdentity
    status: str
    reference_distance: float | None
    fractional_shift: float | None
    cosine: float | None
    orthogonal_shift: float | None


@dataclass(frozen=True)
class CHESPAAnalysis(CitedResult):
    context: NMRShiftContext
    conditions: tuple[str, ...]
    profiles: tuple[NMRShiftProfile, ...]
    nitrogen_scale: float
    minimum_reference_shift: float
    projections: tuple[CHESPAProjection, ...]


def analyze_chespa(
    context,
    *,
    reference,
    activated,
    perturbed,
    profiles,
    nitrogen_scale=0.2,
    minimum_reference_shift=0.05,
):
    """Project A=(perturbed-reference) on B=(activated-reference), in ppm.

    Input profiles follow (reference, activated, perturbed). Return signed
    X=(A.B)/|B|², cos(theta), and perpendicular displacement. A zero A has X=0
    and an undefined angle. B must exceed the explicit resolution cutoff.
    Negative X, X>1 and off-axis responses remain visible. This is a relative
    shift, not an absolute population: fast exchange and a common two-state
    shift axis require independent evidence. No measurement errors are fitted.
    """
    conditions, profiles, scale = _panel(
        context, (reference, activated, perturbed), profiles, nitrogen_scale
    )
    cutoff = _finite(minimum_reference_shift, "reference resolution")
    if cutoff < 0:
        raise ValueError("reference resolution must be nonnegative")
    results = []
    for row in profiles:
        if any(s is None for s in row.shifts):
            results.append(
                CHESPAProjection(
                    row.residue, "missing_assignment", None, None, None, None
                )
            )
            continue
        r, b, a = row.shifts
        ax, ay = (
            _finite(a.proton - r.proton, "shift"),
            _finite(scale * (a.nitrogen - r.nitrogen), "shift"),
        )
        bx, by = (
            _finite(b.proton - r.proton, "shift"),
            _finite(scale * (b.nitrogen - r.nitrogen), "shift"),
        )
        length = _finite(hypot(bx, by), "reference distance")
        if length <= cutoff:
            results.append(
                CHESPAProjection(
                    row.residue, "unresolved_reference", length, None, None, None
                )
            )
            continue
        ux, uy = bx / length, by / length
        along = _finite(fsum((ax * ux, ay * uy)), "projection")
        x = _finite(along / length, "fractional shift")
        a_length = _finite(hypot(ax, ay), "perturbation distance")
        cosine = None if a_length == 0 else max(-1.0, min(1.0, along / a_length))
        perpendicular = _finite(abs(fsum((ax * uy, -ay * ux))), "orthogonal shift")
        results.append(
            CHESPAProjection(row.residue, "computed", length, x, cosine, perpendicular)
        )
    criteria = (
        ((CHESPA, "CHESPA signed projection and angle, Eq. 1"),)
        if any(r.status == "computed" for r in results)
        else ()
    )
    return CHESPAAnalysis(
        context,
        conditions,
        profiles,
        scale,
        cutoff,
        tuple(results),
        attribution=record("analyze_chespa", *criteria),
    )


def _correlation(x, y):
    # Center after scaling to avoid overflow in squared deviations.
    def centered(values):
        scale = max(map(abs, values))
        if not scale:
            return None
        values = tuple(v / scale for v in values)
        mean = fsum(v / len(values) for v in values)
        values = tuple(v - mean for v in values)
        norm = hypot(*values)
        return None if norm == 0 else tuple(v / norm for v in values)

    x, y = centered(x), centered(y)
    return (
        None
        if x is None or y is None
        else max(-1.0, min(1.0, fsum(a * b for a, b in zip(x, y, strict=True))))
    )


@dataclass(frozen=True)
class CHESCAPair:
    first: ResidueIdentity
    second: ResidueIdentity
    correlation: float
    linked: bool
    leave_one_out: tuple[tuple[str, float | None], ...]


@dataclass(frozen=True)
class CHESCACorrelations(CitedResult):
    """Correlation clusters only; no functional network assignment or SVD."""

    context: NMRShiftContext
    conditions: tuple[str, ...]
    profiles: tuple[NMRShiftProfile, ...]
    nitrogen_scale: float
    absolute_correlation_cutoff: float
    minimum_combined_range: float
    excluded: tuple[tuple[ResidueIdentity, str], ...]
    pairs: tuple[CHESCAPair, ...]
    clusters: tuple[tuple[ResidueIdentity, ...], ...]


def analyze_chesca_correlations(
    context,
    *,
    conditions,
    profiles,
    nitrogen_scale=0.2,
    absolute_correlation_cutoff=0.98,
    minimum_combined_range=0.0,
):
    """Correlate delta_H + w_N*delta_N and cut single linkage at |r| >= cutoff.

    Missing assignments exclude that residue from the whole common panel.
    Constant/unresolved profiles are retained as exclusions. Signed correlations
    are preserved although clustering uses absolute values. Connected components
    are exactly the single-linkage cut; not every pair in a cluster must pass.
    Leave-one-condition-out values (at least four conditions) are sensitivity
    diagnostics, not confidence intervals or independent replicas. These are
    candidate concerted responses; binding-versus-activation assignment and the
    original CHESCA SVD stage are not performed here.
    """
    conditions, profiles, scale = _panel(context, conditions, profiles, nitrogen_scale)
    if len(conditions) < 3:
        raise ValueError("at least three perturbation conditions are required")
    cutoff = _finite(absolute_correlation_cutoff, "correlation cutoff")
    resolution = _finite(minimum_combined_range, "combined-shift resolution")
    if not 0 < cutoff <= 1 or resolution < 0:
        raise ValueError(
            "require 0 < correlation cutoff <= 1 and nonnegative resolution"
        )
    eligible, excluded = [], []
    for row in profiles:
        if any(s is None for s in row.shifts):
            excluded.append((row.residue, "missing_assignment"))
            continue
        values = tuple(
            _finite(fsum((s.proton, scale * s.nitrogen)), "combined shift")
            for s in row.shifts
        )
        if (
            max(values) - min(values) <= resolution
            or _correlation(values, values) is None
        ):
            excluded.append((row.residue, "unresolved_variation"))
        else:
            eligible.append((row.residue, values))
    pairs, groups = [], [{i} for i in range(len(eligible))]
    for i, (first, x) in enumerate(eligible):
        for j in range(i + 1, len(eligible)):
            second, y = eligible[j]
            r = _correlation(x, y)
            loo = (
                tuple(
                    (condition, _correlation(x[:k] + x[k + 1 :], y[:k] + y[k + 1 :]))
                    for k, condition in enumerate(conditions)
                )
                if len(conditions) >= 4
                else ()
            )
            linked = abs(r) >= cutoff
            pairs.append(CHESCAPair(first, second, r, linked, loo))
            if linked:
                left = next(g for g in groups if i in g)
                right = next(g for g in groups if j in g)
                if left is not right:
                    left.update(right)
                    groups.remove(right)
    clusters = tuple(tuple(eligible[i][0] for i in sorted(group)) for group in groups)
    criteria = (
        (
            (
                CHESCA,
                "CHESCA residue Pearson correlations and absolute single-linkage cut",
            ),
        )
        if pairs
        else ()
    )
    return CHESCACorrelations(
        context,
        conditions,
        profiles,
        scale,
        cutoff,
        resolution,
        tuple(excluded),
        tuple(pairs),
        clusters,
        attribution=record("analyze_chesca_correlations", *criteria),
    )
