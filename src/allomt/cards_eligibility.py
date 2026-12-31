"""Check whether CARDS disorder comparisons have matched recording and support."""

from dataclasses import dataclass

from ._private.validation import _sequence
from .cards import CardsAnalysis
from .functional_modulation import _text


@dataclass(frozen=True)
class CardsRegimeSupport:
    """Counts on frames assigned for both reporters, pooled and by segment."""

    condition: str
    common_frames: int
    first_counts: tuple[int, int]
    second_counts: tuple[int, int]
    segments: tuple[tuple[str, tuple[int, int], tuple[int, int]], ...]
    sufficient: bool


@dataclass(frozen=True)
class CardsComparisonEligibility:
    """Input eligibility for a disorder contrast, not significance or equilibrium."""

    analyses: tuple[CardsAnalysis, ...]
    first: str
    second: str
    minimum_regime_frames: int
    status: str
    mismatches: tuple[str, ...]
    support: tuple[CardsRegimeSupport, ...]


def assess_cards_eligibility(analyses, *, first, second, minimum_regime_frames=25):
    """Require matched reporter definitions/cadence and both common-frame regimes.

    Count ordered/disordered labels only where both reporters are assigned.
    Keep per-segment counts; the declared threshold applies to pooled counts,
    not independent samples. Equal cadence is necessary, not proof of temporal
    resolution. A second cadence must be analyzed separately. Reuse existing
    CARDS labels, without refitting or claiming a new literature calculation.
    """
    _text(first, "first reporter")
    _text(second, "second reporter")
    if first == second:
        raise ValueError("select two distinct reporters")
    if type(minimum_regime_frames) is not int or minimum_regime_frames < 1:
        raise ValueError("minimum_regime_frames must be a positive integer")
    analyses = _sequence(analyses, "CARDS analyses")
    if not analyses or any(not isinstance(row, CardsAnalysis) for row in analyses):
        raise TypeError("supply nonempty CardsAnalysis records")
    signatures, support = [], []
    for analysis in analyses:
        reference = analysis.trajectories[0]
        definitions = {row.name: row for row in reference.dihedrals}
        dynamics = {row.name: row for row in analysis.dynamics}
        if not {first, second} <= definitions.keys():
            raise ValueError("selected reporters must occur in every analysis")
        signature = {
            "target": reference.target,
            "frame_interval": reference.frame_interval,
            "likelihood_cutoff": analysis.likelihood_cutoff,
            "reporters": tuple(
                (
                    name,
                    definitions[name].centers,
                    definitions[name].core_width,
                    definitions[name].atom_indices,
                )
                for name in (first, second)
            ),
        }
        signatures.append(signature)
        first_total, second_total, rows = [0, 0], [0, 0], []
        for a, b in zip(
            dynamics[first].assignments, dynamics[second].assignments, strict=True
        ):
            if a.segment_id != b.segment_id:
                raise ValueError("CARDS assignments must align by segment")
            left, right = [0, 0], [0, 0]
            for x, y in zip(a.disorder, b.disorder, strict=True):
                if x is not None and y is not None:
                    left[x] += 1
                    right[y] += 1
            for label in (0, 1):
                first_total[label] += left[label]
                second_total[label] += right[label]
            rows.append((a.segment_id, tuple(left), tuple(right)))
        support.append(
            CardsRegimeSupport(
                reference.condition,
                sum(first_total),
                tuple(first_total),
                tuple(second_total),
                tuple(rows),
                min(first_total + second_total) >= minimum_regime_frames,
            )
        )
    if len({row.condition for row in support}) != len(support):
        raise ValueError("each comparison condition must be unique")
    mismatches = tuple(
        key
        for key in signatures[0]
        if any(row[key] != signatures[0][key] for row in signatures[1:])
    )
    status = (
        "incompatible"
        if mismatches
        else (
            "supported"
            if all(row.sufficient for row in support)
            else "insufficient_regime_support"
        )
    )
    return CardsComparisonEligibility(
        analyses,
        first,
        second,
        minimum_regime_frames,
        status,
        mismatches,
        tuple(support),
    )
