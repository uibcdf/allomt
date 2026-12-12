"""Select candidates against declared allosteric effects and uncertainty."""

from collections.abc import Mapping
from dataclasses import dataclass
from math import inf
from operator import lt
from typing import Literal

from .functional_dose_profile import (
    FunctionalDoseComparison,
    FunctionalDoseProfile,
    _assay_at_dose,
    _concentration,
)
from .functional_modulation import (
    _EFFECT_CONDITIONS,
    FunctionalAssay,
    FunctionalChange,
    _finite,
    _text,
)
from .functional_replicates import PairedFunctionalModulation

_DesignEffect = Literal[
    "modulation", "intervention_effect", "intervention_at_fixed_probe"
]
_ASSAY_FIELDS = ("target", "endpoint", "probe", "conditions", "unit")
_Status = Literal["meets", "fails", "unresolved"]
_Reason = Literal[
    "within_required_range",
    "outside_required_range",
    "overlaps_required_range",
    "missing_dose_pair",
    "missing_conditions",
    "missing_paired_experiments",
    "missing_bounds",
]


def _criterion_range(minimum, maximum):
    if minimum is None and maximum is None:
        raise ValueError("declare at least one criterion threshold")
    lower = None if minimum is None else _finite(minimum, "criterion minimum")
    upper = None if maximum is None else _finite(maximum, "criterion maximum")
    if lower is not None and upper is not None and lower > upper:
        raise ValueError("criterion minimum must be at most its maximum")
    return lower, upper


def _selection_status(statuses):
    statuses = set(statuses)
    if "fails" in statuses:
        return "fails"
    if "unresolved" in statuses:
        return "unresolved"
    return "meets"


@dataclass(frozen=True)
class FunctionalDesignCriterion:
    """An inclusive range for one effect at an exact pair of concentrations."""

    effect: _DesignEffect
    probe_concentration: float
    intervention_concentration: float
    minimum: float | None = None
    maximum: float | None = None

    def __post_init__(self):
        if self.effect not in (
            "modulation",
            "intervention_effect",
            "intervention_at_fixed_probe",
        ):
            raise ValueError("unsupported functional design effect")
        probe = _concentration(self.probe_concentration, "probe")
        intervention = _concentration(self.intervention_concentration, "intervention")
        if probe == 0 or intervention == 0:
            raise ValueError("criteria require two positive concentrations")
        object.__setattr__(self, "probe_concentration", probe)
        object.__setattr__(self, "intervention_concentration", intervention)
        minimum, maximum = _criterion_range(self.minimum, self.maximum)
        object.__setattr__(self, "minimum", minimum)
        object.__setattr__(self, "maximum", maximum)


@dataclass(frozen=True)
class FunctionalDesignObjective:
    """Require functional ranges in the declared assay and concentration units."""

    target: str
    endpoint: str
    probe: str
    conditions: str
    unit: str
    concentration_unit: str
    criteria: tuple[FunctionalDesignCriterion, ...]

    def __post_init__(self):
        for field in (*_ASSAY_FIELDS, "concentration_unit"):
            _text(getattr(self, field), field)
        criteria = tuple(self.criteria)
        if not criteria or any(
            not isinstance(row, FunctionalDesignCriterion) for row in criteria
        ):
            raise ValueError("declare at least one FunctionalDesignCriterion")
        keys = {
            (row.effect, row.probe_concentration, row.intervention_concentration)
            for row in criteria
        }
        if len(keys) != len(criteria):
            raise ValueError("declare one criterion per effect and dose pair")
        object.__setattr__(self, "criteria", criteria)


@dataclass(frozen=True)
class FunctionalCriterionDecision:
    """Threshold outcome with the contributing comparison and missing controls."""

    criterion: FunctionalDesignCriterion
    status: _Status
    reason: _Reason
    comparison: FunctionalDoseComparison | None = None
    change: FunctionalChange | None = None
    missing_conditions: tuple[str, ...] = ()


@dataclass(frozen=True)
class FunctionalCandidateDecision:
    """One candidate with its assay, site identity and full criterion outcomes."""

    candidate_id: str
    assay: FunctionalAssay
    status: _Status
    criteria: tuple[FunctionalCriterionDecision, ...]


@dataclass(frozen=True)
class FunctionalCandidateSelection:
    """Decisions under one declared objective in candidate input order."""

    objective: FunctionalDesignObjective
    decisions: tuple[FunctionalCandidateDecision, ...]

    @property
    def selected(self) -> tuple[str, ...]:
        """Return the candidate IDs whose intervals meet all requirements."""
        return tuple(
            row.candidate_id for row in self.decisions if row.status == "meets"
        )


def _dose_comparisons(candidate_id, profile, objective):
    if not isinstance(profile, FunctionalDoseProfile):
        raise TypeError("candidate profiles must be FunctionalDoseProfile records")
    if profile.concentration_unit != objective.concentration_unit:
        raise ValueError(
            f"candidate {candidate_id!r} uses a different concentration unit"
        )
    for field in _ASSAY_FIELDS:
        if getattr(profile.assay, field) != getattr(objective, field):
            raise ValueError(
                f"candidate {candidate_id!r} has a different assay {field}"
            )
    comparisons = {}
    for point in profile.comparisons:
        probe = _concentration(point.probe_concentration, "probe")
        intervention = _concentration(point.intervention_concentration, "intervention")
        pair = probe, intervention
        if probe == 0 or intervention == 0 or pair in comparisons:
            raise ValueError(
                f"invalid or duplicate dose pair {pair} in candidate {candidate_id!r}"
            )
        if point.result.assay != _assay_at_dose(
            profile.assay, probe, intervention, profile.concentration_unit
        ):
            raise ValueError(
                f"assay at dose pair {pair} disagrees with candidate {candidate_id!r}"
            )
        comparisons[pair] = point
    return comparisons


def _threshold_decision(criterion, change, *, less=lt):
    if change.bounds is None:
        return "unresolved", "missing_bounds"
    lower, upper = (_finite(value, "effect bound") for value in change.bounds)
    if not lower <= change.value <= upper:
        raise ValueError("effect bounds must enclose the reported value")
    minimum = -inf if criterion.minimum is None else criterion.minimum
    maximum = inf if criterion.maximum is None else criterion.maximum
    if not less(lower, minimum) and not less(maximum, upper):
        return "meets", "within_required_range"
    if less(upper, minimum) or less(maximum, lower):
        return "fails", "outside_required_range"
    return "unresolved", "overlaps_required_range"


def _observed_effect(point, effect, unit):
    result = point.result
    if isinstance(result, PairedFunctionalModulation):
        evidence = result.effects[effect]
        change = evidence.change
        if change is None:
            return None, evidence.missing_conditions
    else:
        missing = tuple(
            name for name in _EFFECT_CONDITIONS[effect] if getattr(result, name) is None
        )
        if missing:
            return None, missing
        change = getattr(result, effect)
    if change is None or change.unit != unit:
        raise ValueError(
            "a complete comparison must report the effect on the declared assay unit"
        )
    return change, ()


def _evaluate_criterion(criterion, point, unit):
    if point is None:
        return FunctionalCriterionDecision(criterion, "unresolved", "missing_dose_pair")
    change, missing = _observed_effect(point, criterion.effect, unit)
    if change is None:
        reason = "missing_conditions" if missing else "missing_paired_experiments"
        return FunctionalCriterionDecision(
            criterion,
            "unresolved",
            reason,
            comparison=point,
            missing_conditions=missing,
        )
    status, reason = _threshold_decision(criterion, change)
    return FunctionalCriterionDecision(criterion, status, reason, point, change)


def _candidate_decision(candidate_id, assay, objective, comparisons):
    criteria = tuple(
        _evaluate_criterion(
            criterion,
            comparisons.get(
                (criterion.probe_concentration, criterion.intervention_concentration)
            ),
            objective.unit,
        )
        for criterion in objective.criteria
    )
    status = _selection_status(row.status for row in criteria)
    return FunctionalCandidateDecision(candidate_id, assay, status, criteria)


def select_functional_candidates(
    profiles: Mapping[str, FunctionalDoseProfile],
    *,
    objective: FunctionalDesignObjective,
) -> FunctionalCandidateSelection:
    """Evaluate candidate dose profiles against one functional objective.

    Supply measured or paired functional dose profiles on the objective's
    target, endpoint, probe, assay conditions and exact units. Include the
    shared normalization in the assay declaration. Candidate interventions
    and mapped sites may differ. Each criterion uses its exact dose pair.
    The intervention-only effect requires the basal and intervention-only
    observations. The effect at fixed probe uses the probe-only and combined
    observations. The net modulation contrast requires all four observations.

    A complete interval inside the inclusive range meets a criterion. A
    disjoint interval fails it. Missing data, absent bounds and partial
    overlap leave it unresolved. A candidate meets the objective when every
    criterion meets it and fails when any criterion fails. Other candidates
    remain unresolved. Every criterion retains its evidence and outcome.
    A joint uncertainty claim across criteria or candidates requires bounds
    with joint coverage at that scope.
    """
    decisions = []
    for candidate_id, profile in profiles.items():
        _text(candidate_id, "candidate ID")
        comparisons = _dose_comparisons(candidate_id, profile, objective)
        decisions.append(
            _candidate_decision(candidate_id, profile.assay, objective, comparisons)
        )
    return FunctionalCandidateSelection(objective, tuple(decisions))
