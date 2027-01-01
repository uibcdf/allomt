"""Complete CHESCA's matrix decomposition and condition-partition comparison."""

from dataclasses import dataclass
from math import fsum, hypot, isclose

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import CHESCA
from .functional_modulation import _finite, _text
from .functional_mutation import ResidueIdentity
from .nmr_allostery import (
    CHESCACorrelations,
    NMRShiftContext,
    NMRShiftProfile,
    _correlation,
    _panel,
)


def _combined(profile, scale):
    return tuple(
        _finite(fsum((s.proton, scale * s.nitrogen)), "combined shift")
        for s in profile.shifts
    )


@dataclass(frozen=True)
class CHESCASVD(CitedResult):
    context: NMRShiftContext
    conditions: tuple[str, ...]
    profiles: tuple[NMRShiftProfile, ...]
    reference_condition: str
    nitrogen_scale: float
    minimum_combined_range: float
    relative_rank_tolerance: float
    residues: tuple[ResidueIdentity, ...]
    excluded: tuple[tuple[ResidueIdentity, str], ...]
    contrasts: tuple[str, ...]
    column_means: tuple[float, ...]
    centered_shifts: tuple[tuple[float, ...], ...]
    singular_values: tuple[float, ...]
    variance_fractions: tuple[float, ...]
    residue_scores: tuple[tuple[float, ...], ...]
    condition_loadings: tuple[tuple[float, ...], ...]
    rank: int
    degenerate_components: tuple[tuple[int, int], ...]
    relative_reconstruction_error: float | None
    status: str


def decompose_chesca_shifts(
    context,
    *,
    conditions,
    profiles,
    reference_condition,
    array_backend,
    nitrogen_scale=0.2,
    minimum_combined_range=0.0,
    relative_rank_tolerance=1e-10,
    max_matrix_cells=100000,
):
    """SVD of reference-relative shifts, mean-centered across residues by column.

    Follow Selvaratnam et al. (2011): columns are condition-minus-reference
    contrasts, rows are complete assigned residues; scores are U*S and loadings
    are V. Pass NumPy explicitly as array_backend. Keep every thin-SVD component,
    state the numerical rank and flag nearly equal positive singular values.
    Sign orientation is deterministic, but a degenerate subspace has no unique
    individual axes. Components are not automatically named binding/activation.
    No scaling to unit variance, missing-value imputation or functional fitting.
    """
    conditions, profiles, scale = _panel(context, conditions, profiles, nitrogen_scale)
    if len(conditions) < 3 or reference_condition not in conditions:
        raise ValueError(
            "require at least three conditions and an identified reference"
        )
    resolution = _finite(minimum_combined_range, "shift resolution")
    tolerance = _finite(relative_rank_tolerance, "rank tolerance")
    if resolution < 0 or not 0 < tolerance < 1:
        raise ValueError("require nonnegative resolution and 0 < rank tolerance < 1")
    if type(max_matrix_cells) is not int or max_matrix_cells < 1:
        raise ValueError("max_matrix_cells must be a positive integer")
    if len(profiles) * (len(conditions) - 1) > max_matrix_cells:
        raise ValueError("NMR matrix exceeds the declared work budget")
    index = conditions.index(reference_condition)
    contrasts = tuple(c for c in conditions if c != reference_condition)
    rows, residues, excluded = [], [], []
    for profile in profiles:
        if None in profile.shifts:
            excluded.append((profile.residue, "missing_assignment"))
            continue
        values = _combined(profile, scale)
        if max(values) - min(values) <= resolution:
            excluded.append((profile.residue, "unresolved_variation"))
            continue
        rows.append(
            tuple(
                _finite(v - values[index], "relative shift")
                for j, v in enumerate(values)
                if j != index
            )
        )
        residues.append(profile.residue)
    means = (
        tuple(fsum(row[j] / len(rows) for row in rows) for j in range(len(contrasts)))
        if rows
        else ()
    )
    centered = tuple(
        tuple(_finite(v - means[j], "centered shift") for j, v in enumerate(row))
        for row in rows
    )
    norm = _finite(hypot(*(v for row in centered for v in row)), "matrix norm")
    singular, variance, scores, loadings, degenerate = (), (), (), (), ()
    rank, error, criteria, backend = 0, None, (), None
    status = "no_complete_profiles" if not rows else "zero_variance"
    if norm:
        matrix = array_backend.asarray(centered, dtype=float)
        u, s, vt = array_backend.linalg.svd(matrix, full_matrices=False)
        count = min(len(rows), len(contrasts))
        if (
            u.shape != (len(rows), count)
            or s.shape != (count,)
            or vt.shape != (count, len(contrasts))
        ):
            raise ValueError("SVD backend returned incompatible axes")
        singular = tuple(_finite(float(v), "singular value") for v in s)
        if (
            any(v < 0 for v in singular)
            or any(a < b for a, b in zip(singular, singular[1:]))
            or singular[0] == 0
        ):
            raise ValueError("SVD backend returned invalid singular values")
        signs = tuple(
            1
            if float(
                vt[k, max(range(len(contrasts)), key=lambda j: abs(float(vt[k, j])))]
            )
            >= 0
            else -1
            for k in range(count)
        )
        scores = tuple(
            tuple(
                _finite(float(u[i, k]) * singular[k] * signs[k], "residue score")
                for k in range(count)
            )
            for i in range(len(rows))
        )
        loadings = tuple(
            tuple(
                _finite(float(vt[k, j]) * signs[k], "condition loading")
                for k in range(count)
            )
            for j in range(len(contrasts))
        )
        scaled = tuple(v / singular[0] for v in singular)
        total = fsum(v * v for v in scaled)
        variance = tuple(v * v / total for v in scaled)
        rank = sum(v > tolerance for v in scaled)
        degenerate = tuple(
            (i, j)
            for i in range(rank)
            for j in range(i + 1, rank)
            if isclose(scaled[i], scaled[j], rel_tol=tolerance, abs_tol=0)
        )
        error = (
            hypot(
                *(
                    centered[i][j]
                    - fsum(scores[i][k] * loadings[j][k] for k in range(count))
                    for i in range(len(rows))
                    for j in range(len(contrasts))
                )
            )
            / norm
        )
        if not error <= 1e-8:
            raise ArithmeticError("SVD reconstruction does not match the input matrix")
        status, backend = "decomposed", array_backend
        criteria = (
            (
                CHESCA,
                "CHESCA reference-relative, column-centered SVD; residue scores and condition loadings",
            ),
        )
    return CHESCASVD(
        context,
        conditions,
        profiles,
        reference_condition,
        scale,
        resolution,
        tolerance,
        tuple(residues),
        tuple(excluded),
        contrasts,
        means,
        centered,
        singular,
        variance,
        scores,
        loadings,
        rank,
        degenerate,
        error,
        status,
        attribution=record("decompose_chesca_shifts", *criteria, array_backend=backend),
    )


@dataclass(frozen=True)
class NMRConditionLabel:
    condition: str
    binding_group: str | None
    activity_group: str | None
    provenance: str

    def __post_init__(self):
        _text(self.condition, "condition")
        _text(self.provenance, "independent functional label provenance")
        for name in ("binding_group", "activity_group"):
            if getattr(self, name) is not None:
                _text(getattr(self, name), name)


@dataclass(frozen=True)
class CHESCAConditionComparison(CitedResult):
    analysis: CHESCACorrelations
    residues: tuple[ResidueIdentity, ...]
    labels: tuple[NMRConditionLabel, ...]
    absolute_correlation_cutoff: float
    condition_correlations: tuple[tuple[float | None, ...], ...]
    condition_clusters: tuple[tuple[str, ...], ...]
    binding_partition_matches: bool | None
    activity_partition_matches: bool | None
    status: str


def compare_chesca_condition_groups(
    analysis, *, residues, labels, absolute_correlation_cutoff
):
    """Cluster conditions across a declared residue set and compare given labels.

    Use the original CHESCA condition-correlation stage on absolute combined
    shifts. Supply the cutoff and independent labels before examining the result;
    no threshold is tuned to recover a desired label. Compare exact partitions,
    not cluster names. Missing labels, a single functional group or undefined
    condition correlations withhold the corresponding interpretation. Even an
    exact partition match is descriptive compatibility, not causal proof.
    """
    if not isinstance(analysis, CHESCACorrelations):
        raise TypeError("supply CHESCACorrelations")
    residues = _sequence(residues, "declared cluster residues")
    if (
        len(residues) < 2
        or any(not isinstance(r, ResidueIdentity) for r in residues)
        or len(set(residues)) != len(residues)
    ):
        raise ValueError("supply at least two distinct residue identities")
    available = {
        p.residue: p
        for p in analysis.profiles
        if p.residue not in {r for r, _ in analysis.excluded}
    }
    if any(r not in available for r in residues):
        raise ValueError("condition analysis requires complete eligible residues")
    labels = _sequence(labels, "condition labels")
    if (
        any(not isinstance(r, NMRConditionLabel) for r in labels)
        or tuple(r.condition for r in labels) != analysis.conditions
    ):
        raise ValueError("labels must match the exact ordered condition panel")
    cutoff = _finite(absolute_correlation_cutoff, "condition cutoff")
    if not 0 < cutoff <= 1:
        raise ValueError("condition cutoff must lie in (0, 1]")
    matrix = tuple(_combined(available[r], analysis.nitrogen_scale) for r in residues)
    columns = tuple(zip(*matrix, strict=True))
    correlations = tuple(tuple(_correlation(a, b) for b in columns) for a in columns)
    groups = [{i} for i in range(len(columns))]
    unresolved = any(v is None for row in correlations for v in row)
    for i in range(len(columns)):
        for j in range(i + 1, len(columns)):
            value = correlations[i][j]
            if value is not None and abs(value) >= cutoff:
                left, right = (
                    next(g for g in groups if i in g),
                    next(g for g in groups if j in g),
                )
                if left is not right:
                    left.update(right)
                    groups.remove(right)
    membership = {i: g for g, group in enumerate(groups) for i in group}

    def matches(field):
        values = tuple(getattr(row, field) for row in labels)
        if unresolved or None in values or len(set(values)) < 2:
            return None
        return all(
            (membership[i] == membership[j]) == (values[i] == values[j])
            for i in range(len(values))
            for j in range(i + 1, len(values))
        )

    clusters = tuple(
        tuple(analysis.conditions[i] for i in sorted(group)) for group in groups
    )
    return CHESCAConditionComparison(
        analysis,
        residues,
        labels,
        cutoff,
        correlations,
        clusters,
        matches("binding_group"),
        matches("activity_group"),
        "unresolved_condition_variation" if unresolved else "compared",
        attribution=record(
            "compare_chesca_condition_groups",
            (
                CHESCA,
                "condition correlations and supplied binding/activation partition comparison",
            ),
        ),
    )
